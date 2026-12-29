# 39_contact_reviews/section_39g1_control_marks.R
# Which windows carry strong H3K27me3 before any mutant contact is examined?
# Unit  a 25 kb mm10 bin and its four control marks or ages
# Inputs  37d2 lab25 masks and weights, 02a–b signal grid and metadata,
#         03a genes, original BigWigs for ten control checks per track
# Outputs  39_contact_reviews/tables/{mark_grid.rds,control_signal.rds,
#          hox.tsv,chromatin.tsv,chromatin_probes.tsv,control_coverage.tsv}
# Working directory  research/R. Rscript 39_contact_reviews/section_39g1_control_marks.R
# On EC2 set BAP1_BINS to the complete regenerated 02b signal directory.

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("39_contact_reviews/histone_panels.R")
setDTthreads(1L)
out <- "39_contact_reviews/tables"
signal_dir <- Sys.getenv("BAP1_BINS", "02_chromatin_signals/bins")
maps <- readRDS("37_nuclear/tables/lab25_grid.rds")
genes <- fread("03_regions/tables/genes.tsv.gz")
catalog <- fread("02_chromatin_signals/tables/individual_tracks.tsv")
marks <- c(adult_me3 = 4L, P12_me3 = 4L, adult_ac = 5L, adult_ring = 3L)
np <- reticulate::import("numpy", convert = FALSE)
pybw <- reticulate::import("pyBigWig", convert = FALSE)

# 39g1.1  Intersect library masks before ranking a control track ------------
# Chapter 37 kept full autosomal windows outside two blacklists with a
# positive GW_ICE multiplier between 0.2 and 5 times its autosomal median
# in every library. Apply the review's wider chr6 and chr8 exclusions too.
grid <- copy(maps$bins)
stopifnot(all(maps$sources$normalization == "GW_ICE"), !any(maps$sources$divisive),
          ncol(maps$weights) == 12L)
supported <- rowSums(is.finite(maps$weights) & maps$weights >= .2 & maps$weights <= 5) == 12L
initial <- supported & maps$clean & maps$full & grid$chrom %in% autosomes
stopifnot(identical(initial, maps$common))
extra <- data.table(chrom = c("chr6","chr8"), start = c(64725000L,30000000L), end = c(64735000L,72000000L))
masked <- countOverlaps(as_bed_ranges(grid), as_bed_ranges(extra), ignore.strand = TRUE) > 0L
grid[, valid := initial & !masked]
coverage <- grid[, .(all_bins = .N, common = sum(initial[.I]), additional_loss = sum(initial[.I] & masked[.I]),
                     valid = sum(valid)), by = chrom]
print(coverage[additional_loss > 0L])
cat(sum(initial), "common bins and", sum(grid$valid), "after wider exclusions\n")
hox <- genes[grepl("^Hox[abcd][0-9]+$", name),
             .(start = min(start) - 1000000L, end = max(end) + 1000000L), by = chrom]
setorder(hox, chrom)
stopifnot(nrow(hox) == 4L)
grid[, hox := countOverlaps(as_bed_ranges(grid), as_bed_ranges(hox), ignore.strand = TRUE) > 0L]
write_precise(hox, file.path(out, "hox.tsv"))
write_precise(coverage, file.path(out, "control_coverage.tsv"))

# 39g1.2  Measure each original library on exactly those coordinates -------
# Reopen the native BigWigs at the same ten sampled positions per library.
# This verifies the mean signal before any percentile transformation.
valid <- which(grid$valid)
rng <- np$random$default_rng(45532L)
probes <- as.integer(array_from_file(rng$choice(np$array(valid), size = 10L, replace = FALSE)))
check_positions <- function(row, signal) {
    bw <- pybw$open(row$path)
    on.exit(bw$close())
    direct <- vapply(probes, function(i) {
        reticulate::py_to_r(bw$stats(grid$chrom[i], as.integer(grid$start[i]), as.integer(grid$end[i]),
                                    type = "mean", exact = TRUE))[[1L]]
    }, 0)
    deviation <- abs(direct - signal[probes])
    result <- cbind(data.table(track = row$track), grid[probes, .(chrom, start, end)],
                  data.table(direct, from_bins = signal[probes], error = deviation))
    bad <- which(deviation > 1e-6 + 3e-6 * abs(direct))
    if (length(bad)) { print(result[bad[1]]); stop("BigWig mean discrepancy") }
    result
}
catalog[, assay := paste(stage, mark, sep = "_")]
controls <- catalog[role == "primary" & condition == "ctrl" & assay %in% names(marks)]
ring_paths <- controls[assay == "adult_ring", path]
stopifnot(length(ring_paths) == 3L,
          all(sort(as.integer(sub("^.*260810_index_([0-9]+)_.*$", "\\1", ring_paths))) == c(1,3,5)))
signals <- ranks <- diagnostics <- list()
for (key in names(marks)) {
    selected <- controls[assay == key]
    stopifnot(nrow(selected) == marks[[key]])
    for (i in seq_len(nrow(selected))) {
        track <- selected$track[i]
        source_check <- readRDS(file.path(signal_dir, paste0(track, ".rds")))
        stopifnot(source_check$source == selected$sha256[i],
             unname(source_check$check) == unname(tools::md5sum(file.path(signal_dir, paste0(track, ".h5")))))
        values <- track_means_25(track, grid, signal_dir)
        diagnostics[[track]] <- check_positions(selected[i], values)
        signals[[track]] <- values
        cat(track, "largest direct error", max(diagnostics[[track]]$error), "\n")
    }

    # 39g1.3  Give each library one vote on the common set ----------------
    # A smaller average rank means stronger control signal. Resolve ties
    # in the average by the original Cooler order before applying cutoffs.
    measured <- do.call(cbind, signals[selected$track])[valid, , drop = FALSE]
    summary <- control_ranks(measured)
    colnames(summary$library_ranks) <- selected$track
    ranks[[key]] <- summary$library_ranks
    set(grid, i = valid, j = key, value = summary$combined)
    set(grid, i = valid, j = paste0(key, "_percent"), value = summary$percent)
}
check <- rbindlist(diagnostics)
by_track <- check[, .(n_windows = .N, max_error = max(error)), by = track]
QC <- controls[, .(track, source = path, source_sha256 = sha256)][by_track, on = "track"]
print(grid[valid == TRUE][order(adult_me3_percent)][1:6, .(chrom, start, adult_me3_percent, adult_ring_percent)])
write_precise(QC, file.path(out, "chromatin.tsv"))
write_precise(check, file.path(out, "chromatin_probes.tsv"))
saveRDS(list(signals = signals, valid_rows = valid, ranks = ranks, controls = controls),
        file.path(out, "control_signal.rds"))
saveRDS(grid, file.path(out, "mark_grid.rds"))
cat("Saved common support and ranks for", nrow(controls), "control libraries in", out, "\n")
