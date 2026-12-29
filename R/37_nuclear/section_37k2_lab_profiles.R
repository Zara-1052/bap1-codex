# 37_nuclear/section_37k2_lab_profiles.R
# How do the lab's quantitative marks vary over the six published panels?
# Unit  one autosomal source interval, by library
# Inputs  01b common CpGs, 02b signal grids, 37k1 annotated lab windows
# Outputs  37_nuclear/tables/site_values.rds and site_values.tsv.gz
# Working directory  research/R. Rscript 37_nuclear/section_37k2_lab_profiles.R

suppressPackageStartupMessages(library(data.table))
source("shared/age_effects.R")
source("shared/measurements.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
bins <- Sys.getenv("BAP1_BINS", "02_chromatin_signals/bins")
lab <- readRDS(file.path(out, "lab_windows.rds"))
tracks <- primary_tracks()
chromosomes <- paste0("chr", 1:19)
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "1"))

# 37k2.1  Give each common CpG one vote and each covered base one vote ------
# The original site averages entered a float32 buffer before fitting.
# Chromatin means at these wider spans stayed in double precision.
measure_chromosome <- function(ch) {
    i <- which(lab$chrom == ch)
    x <- lab[i]
    site <- read_sites(ch)
    dna <- common_cpg_means(site, x$start, x$end)
    stopifnot(all(vapply(dna[-(1:2)], function(y) all(is.na(y) == (dna$ncg == 0L)), TRUE)))
    signal <- lapply(tracks$track, function(id) {
        grid <- read_track(ch, id, bins)
        signal_mean(grid, x$start, x$end)
    })
    names(signal) <- tracks$track
    stopifnot(all(vapply(signal, function(y) all(is.finite(y) & y > -1e-5), TRUE)))
    cat(ch, nrow(x), "intervals,", sum(dna$ncg), "common CpG overlaps\n")
    cbind(data.table(request = i), as.data.table(dna), as.data.table(signal))
}

# 37k2.2  Restore the exact panel order, including intervals with no DNA --
by_chromosome <- parallel::mclapply(chromosomes, measure_chromosome, mc.cores = workers,
                                     mc.preschedule = FALSE)
failed <- which(!vapply(by_chromosome, is.data.frame, TRUE))
if (length(failed)) stop(chromosomes[failed[1L]], " ", by_chromosome[[failed[1L]]])
profiles <- rbindlist(by_chromosome)[order(request)]
stopifnot(identical(profiles$request, seq_len(nrow(lab))))
profiles[, request := NULL]
site_values <- cbind(lab, profiles)
print(site_values[, .(n = .N, zero_common = sum(ncg == 0L), three_or_more = sum(ncg >= 3L)), by = panel])
print(site_values[1, c("chrom", "start", "end", "nref", "ncg", paste0(dna_pools()$sample_id[1], "_hmc"),
                       tracks$track[1]), with = FALSE])
saveRDS(site_values, file.path(out, "site_values.rds"))
write_precise(site_values, file.path(out, "site_values.tsv.gz"))
cat("Saved all unrounded lab measurements in", out, "\n")
