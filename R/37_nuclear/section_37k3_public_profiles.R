# 37_nuclear/section_37k3_public_profiles.R
# Which loci gain signal across normal development or lose it after knockdown?
# Unit  mean signal per mm10 interval from one of six public aggregate tracks
# Inputs  37a file checks and source BigWigs, 37k1 source windows
# Outputs  37_nuclear/tables/{public_profiles.rds,zhao_signal.tsv.gz,
#          public_signal_checks.tsv,public_signal_probes.tsv}
# Working directory  research/R. Rscript 37_nuclear/section_37k3_public_profiles.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges); library(rtracklayer) })
source("shared/measurements.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
root <- Sys.getenv("NUCLEAR_SOURCES", "/data2/codex/work/downloads/nuclear")
labels <- c(d4 = "H3K27ac_IVEd4_ctrl", d8 = "H3K27ac_IVEd8_ctrl", d14 = "H3K27ac_IVEd14_ctrl",
            etv = "H3K27ac_IVEd8_etv1-sg1-2", brd = "H3K27ac_IVEd8_brd4-sg1-2", wt_brd = "P22_Brd4_WT")
catalog <- fread(file.path(out, "external_marks.tsv"))
requests <- readRDS(file.path(out, "requests.rds"))
fai <- fread("/data2/codex/work/reference_data/mm10.fa.fai", header = FALSE)
sizes <- setNames(fai$V2, fai$V1)
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "1"))

# 37k3.1  Verify the native grid and compare against direct BigWig means ----
# First six intervals per chromosome cross 50 bp boundaries by construction.
# Five additional intervals are drawn from the exact panel order, with
# replacement, using the same generator as the archived study.
checked_intervals <- function(signal, reads, decoder, ch, np) {
    number <- as.integer(sub("chr", "", ch))
    rng <- np$random$default_rng(4518L + number)
    a <- as.integer(array_from_file(rng$integers(3200000L, as.integer(sizes[ch] - 100000L), 6L)))
    b <- a + vapply(seq_along(a), function(i) as.integer(reticulate::py_to_r(rng$integers(501L, 20089L))), 0L)
    rng <- np$random$default_rng(151L + number)
    picked <- as.integer(array_from_file(rng$choice(np$array(reads), 5L)))
    start <- c(a, requests$start[picked])
    end <- c(b, requests$end[picked])
    direct <- vapply(seq_along(start), function(i) {
        reticulate::py_to_r(decoder$stats(ch, as.integer(start[i]), as.integer(end[i]),
                                       type = "mean", exact = TRUE))[[1L]]
    }, 0)
    integrated <- signal_mean(signal, start, end)
    # Independently sum just the bins touched by the six grid probes.
    for (i in 1:6) {
        bins <- (a[i] %/% 50L + 1L):ceiling(b[i] / 50)
        v <- signal[bins]
        integrated[i] <- (sum(v) * 50 - a[i] %% 50 * v[1] - (-b[i]) %% 50 * tail(v, 1L)) / (b[i] - a[i])
    }
    error <- abs(direct - integrated)
    stopifnot(all(error[1:6] <= 2e-5 + 5e-6 * abs(direct[1:6])),
              all(error[7:11] <= 1e-6 + 1e-5 * abs(direct[7:11])))
    data.table(chrom = ch, kind = rep(c("grid", "region"), c(6L, 5L)),
               request = c(rep(NA_integer_, 6), picked - 1L), start, end, integrated, direct, error)
}

# 37k3.2  Read each public track once per chromosome ------------------------
# BigWig values are float32. Only the original per-chromosome QC mean used
# a float32 reduction. Preserve that arithmetic and the R double mean.
measure_track <- function(mark) {
    file <- file.path(root, paste0("GSE339012_", labels[[mark]], ".bigwig"))
    sha <- digest::digest(file = file, algo = "sha256")
    stopifnot(catalog$sha256[match(basename(file), catalog$file)] == sha)
    np <- reticulate::import("numpy", convert = FALSE)
    reader <- BigWigFile(file)
    decoder <- reticulate::import("pyBigWig", convert = FALSE)$open(file)
    on.exit(decoder$close())
    values <- rep(NA_real_, nrow(requests))
    diagnostics <- probes <- list()
    for (ch in sort(unique(requests$chrom), method = "radix")) {
        n <- sizes[ch]
        runs <- rtracklayer::import(reader, which = GRanges(ch, IRanges(1L, n)))
        a <- start(runs) - 1L
        b <- end(runs)
        stopifnot(seqlengths(reader)[ch] == n, all(a == c(0L, head(b, -1L))), all(a %% 50L == 0L),
                  all(b > a), tail(b, 1L) == n, all(is.finite(runs$score)), min(runs$score) >= 0)
        signal <- rep(runs$score, ceiling(b / 50) - a %/% 50L)
        i <- which(requests$chrom == ch)
        values[i] <- signal_mean(signal, requests$start[i], requests$end[i])
        p <- checked_intervals(signal, i, decoder, ch, np)
        probes[[ch]] <- cbind(mark = mark, p)
        single_mean <- as.numeric(reticulate::py_to_r(np$mean(np$array(signal, dtype = "float32"))))
        diagnostics[[ch]] <- data.table(mark, chrom = ch, intervals = length(a), n = length(i),
                      error = max(p$error[1:6]), mean = single_mean, mean_double = mean(signal), sha256 = sha)
        cat(mark, ch, length(i), "requested intervals\n")
    }
    stopifnot(all(is.finite(values)), min(values) >= -1e-6)
    list(values = values, qc = rbindlist(diagnostics), probes = rbindlist(probes))
}
measurements <- parallel::mclapply(names(labels), measure_track, mc.cores = workers, mc.preschedule = FALSE)
bad <- which(!vapply(measurements, is.list, TRUE))
if (length(bad)) stop(names(labels)[bad[1]], " ", measurements[[bad[1]]])

# 37k3.3  Keep the external references independent of Bap1 outcomes ---------
values <- as.data.table(setNames(lapply(measurements, "[[", "values"), names(labels)))
profiles <- cbind(requests, values)
print(profiles[, .(n = .N, above_day8_cutoff = sum(d8 >= .15)), by = panel])
saveRDS(profiles, file.path(out, "public_profiles.rds"))
write_precise(profiles[!panel %in% c("lineage", "frank")], file.path(out, "zhao_signal.tsv.gz"))
write_precise(rbindlist(lapply(measurements, "[[", "qc")), file.path(out, "public_signal_checks.tsv"))
write_precise(rbindlist(lapply(measurements, "[[", "probes")), file.path(out, "public_signal_probes.tsv"))
cat("Saved normal and perturbation signals in", out, "\n")
