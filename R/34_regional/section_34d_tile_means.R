# 34_regional/section_34d_tile_means.R
# What does each chromatin library and DNA pool measure in one 25 kb PC1 bin?
# Unit  a jointly mapped 25 kb bin, with all 25 constituent 1 kb tiles
# Inputs  33a PC1 bins, 03b tiles, 01b common CpGs, 02b grids
# Outputs  34_regional/tables/multi25.rds, multi25_libraries.tsv.gz, multi25_probes.tsv.gz
# Working directory  research/R. Rscript 34_regional/section_34d_tile_means.R

suppressPackageStartupMessages(library(data.table))
source("shared/age_effects.R")
source("shared/measurements.R")
source("shared/precision.R")
setDTthreads(1L)
out <- "34_regional/tables"
bins <- readRDS("33_compartments/tables/pc1_bins.rds")
tracks <- primary_tracks()
pools <- dna_pools()
signal_dir <- Sys.getenv("BAP1_BINS", "02_chromatin_signals/bins")
checks <- c("P12_me3_ctrl_230815_1", "adult_ub_mut_all_1", "adult_ac_ctrl_all_1")
labels <- c("mc", "hmc", "total", "fraction")
fields <- as.vector(rbind(paste0(pools$sample_id, "_mc"), paste0(pools$sample_id, "_hmc")))
np <- reticulate::import("numpy", convert = FALSE)

# 34d.1  The original metadata use the catalog's batch terms ---------------
# This design estimates an assay-specific genotype effect within age,
# including separate batch and sex terms when those labels vary.
protein <- as.data.table(tracks[c("track","stage","mark","condition","batch","replicate")])
protein[, sex := "unknown"]
chemical <- rbindlist(lapply(labels, function(mark) {
    data.table(track = paste0(pools$sample_id, "_", mark), stage = pools$stage, mark,
               condition = ifelse(pools$condition == "mutant", "mut", "ctrl"),
               batch = as.character(pools$batch), sex = pools$sex)
}))
metadata <- rbind(protein, chemical, fill = TRUE)
stopifnot(!anyDuplicated(metadata$track))
fwrite(metadata, file.path(out, "multi25_metadata.tsv"), sep = "\t", na = "NA")

# 34d.2  Weight DNA by the number of common sites, signal by tile width ----
# The mean of 25 tile percentages gives too much weight to sparse tiles.
# Preserve empty bins with zero CpGs and undefined fractions.
profile_chr <- function(ch) {
    index <- which(bins$chrom == ch)
    x <- bins[index]
    tiles <- read_tiles(ch)
    stopifnot(all(tiles$chrom == ch), all(tiles$start == 1000L * (seq_len(nrow(tiles)) - 1L)))
    first <- x$start %/% 1000L + 1L
    stopifnot(all(tiles$end[first + 24L] == x$end))
    signal <- as.matrix(tiles[tracks$track])
    fractions <- as.matrix(tiles[fields])
    empty <- tiles$ncg == 0L
    stopifnot(all(rowSums(is.na(fractions)) == length(fields) * empty))
    fractions[empty, ] <- 0
    area <- matrix(0, nrow(x), length(tracks$track), dimnames = list(NULL, tracks$track))
    amount <- matrix(0, nrow(x), length(fields), dimnames = list(NULL, fields))
    ncg <- nref <- integer(nrow(x))
    for (offset in 0:24) {
        row <- first + offset
        area <- area + signal[row, ]
        amount <- amount + fractions[row, ] * tiles$ncg[row]
        ncg <- ncg + tiles$ncg[row]
        nref <- nref + tiles$nref[row]
    }
    avg <- amount / ifelse(ncg > 0L, ncg, NA_real_)
    stopifnot(min(avg, na.rm = TRUE) >= 0, max(avg, na.rm = TRUE) <= 1)
    y <- cbind(as.data.table(area / 25), as.data.table(avg), ncg = ncg, nref = nref)
    for (sample in pools$sample_id) {
        m <- y[[paste0(sample, "_mc")]]
        h <- y[[paste0(sample, "_hmc")]]
        y[, (paste0(sample, "_total")) := m + h]
        y[, (paste0(sample, "_fraction")) := h / (m + h)]
    }
    cat(ch, nrow(x), "bins,", sum(x$clean), "clean, median common sites", median(ncg[x$clean]), "\n")

    # 34d.3  Three unmasked bins per chromosome, checked independently
    # against 01b's integer site values and three original 50 bp grids.
    rng <- np$random$default_rng(30213L + as.integer(sub("chr", "", ch)))
    picks <- as.integer(array_from_file(rng$choice(np$array(which(x$clean)), 3L, replace = FALSE)))
    sites <- read_sites(ch)
    stopifnot(identical(pools$sample_id, dimnames(sites$milli)[[2L]]))
    probes <- lapply(picks, function(k) {
        selected <- sites$common & sites$pos >= x$start[k] & sites$pos < x$end[k]
        stopifnot(sum(selected) == y$ncg[k])
        if (sum(selected) == 0L) return(NULL)
        direct <- as.numeric(t(apply(sites$milli[selected, , , drop = FALSE], 2:3, mean))) / 1000
        data.table(chrom = ch, start = x$start[k], track = fields, direct, measured = avg[k, ], allowance = 1e-7)
    })
    for (name in checks) {
        raw <- read_track(ch, name, signal_dir)
        direct <- vapply(x$start[picks], function(start) mean(raw[start %/% 50L + 1:500]), 0)
        probes[[name]] <- data.table(chrom = ch, start = x$start[picks], track = name,
                                     direct, measured = y[[name]][picks], allowance = 1e-6)
    }
    check <- rbindlist(probes)
    check[, error := abs(measured - direct)]
    if (any(check$error > check$allowance)) { print(check[error > allowance][1]); stop("Direct measurement mismatch") }
    list(rows = cbind(data.table(index), y), probes = check)
}
profiles <- lapply(paste0("chr", 1:19), profile_chr)
assembled <- rbindlist(lapply(profiles, "[[", "rows"))[order(index)]
stopifnot(identical(assembled$index, seq_len(nrow(bins))))
assembled[, index := NULL]
multi25 <- cbind(bins, assembled)
print(multi25[1, c("chrom", "start", "ncg", fields[1:2], tracks$track[1]), with = FALSE])
saveRDS(multi25, file.path(out, "multi25.rds"))
write_precise(multi25[clean & both & flip], file.path(out, "multi25_libraries.tsv.gz"))
write_precise(rbindlist(lapply(profiles, "[[", "probes")), file.path(out, "multi25_probes.tsv.gz"))
cat("Saved the unmasked and masked measurements in", out, "\n")
