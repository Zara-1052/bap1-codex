# Rscript verification/contacts/check_33c.R
# Check 33c1–3 against discovery, legacy mask, the first corrected snapshot
# and current restaging. Ten significant digits give 5e-10 relative error
# at the prior table precision. Counts, masks and memberships are exact.
source("verification/contacts/compare.R")
source("shared/formats.R")
root <- "../investigations/contacts"
review <- "../reviews/audit_contacts"
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
work <- Sys.getenv("WORK", "/data2/codex/work")
out <- "33_compartments/tables"
now <- function(name) fread(file.path(out, paste0(name, ".tsv")))
prior <- function(name) fread(file.path(root, "results", name))
bin_key <- c("timepoint", "chrom", "start", "end")
peak_key <- c("timepoint", "chrom", "Peak_Start", "Peak_End")
summary_key <- c("timepoint", "population", "corrected_direction")
exact <- c("start", "end", "mid", "Peak_Start", "Peak_End", "b25", "b25_bed", "n", "n_bins",
           "n_peaks", "n_positive_PC1", "n_mixed", "nonzero", "same_sign", "n_positive",
           "bins", "concordant", "size", "mixed", "clean", "legacy_mask_clean")
verify <- function(a, b, tag, keys, abs_tol = 0, rel_tol = 5.01e-10)
    check_columns(a, b, tag, keys, tolerance = abs_tol, relative = rel_tol, exact = exact)

peaks <- readRDS(file.path(out, "direction_peaks.rds"))
bins <- now("direction_bins")
summaries <- now("direction_summary")
counts <- readRDS(file.path(out, "early_peak_counts.rds"))
stopifnot(nrow(counts$all) == 25169L, nrow(counts$significant) == 10249L,
          counts$all[, max(abs(log2(mean_ctrl) - Conc_ctrl))] < 5.01e-9,
          counts$all[, max(abs(log2(mean_mut) - Conc_mut))] < 5.01e-9,
          counts$significant[, all(sign(mean_mut - mean_ctrl) == sign(Fold))],
          counts$significant[direction == "gain", sum(all_pairs_agree)] == 2430L,
          counts$significant[direction == "loss", sum(all_pairs_agree)] == 4393L)
tests <- list(
    verify(peaks, prior("direction_peaks.tsv.gz"), "summit", peak_key),
    verify(peaks[b25 != b25_bed | clean != legacy_mask_clean], prior("direction_edge_cases.tsv"), "boundary", peak_key),
    verify(now("direction_checks"), prior("direction_checks.tsv"), "direction", c("timepoint","subset","measure")),
    verify(now("direction_checks_legacy_mask"), fread(file.path(root,"source/direction_checks_legacy_mask.tsv")),
           "previous mask", c("timepoint","subset","measure")),
    verify(now("direction_P12_replicates"), prior("direction_P12_replicates.tsv"), "pair", c("direction","mut","ctrl")),
    verify(now("pc1_orientation"), prior("pc1_orientation.tsv"), "orientation", c("timepoint","sample","chrom","reference")),
    verify(now("direction_coordinate_sensitivity"), prior("direction_coordinate_sensitivity.tsv"), "coordinates",
           c("age","coordinate","direction")),
    verify(bins, prior("direction_bins.tsv.gz"), "original source bins", bin_key),
    verify(summaries, prior("direction_summary.tsv"), "original summary", summary_key),
    verify(bins, fread(file.path(review, "archive/direction_bins.tsv.gz")), "frozen bins", bin_key),
    verify(summaries, fread(file.path(review, "archive/direction_summary.tsv")), "frozen summary", summary_key)
)

# The former checks sampled 120 peaks without replacement in each assay.
# Recreate those positions with the original PCG64 implementation and
# compare to the direct per-base signal rather than the interval sums.
np <- reticulate::import("numpy", convert = FALSE)
pybw <- reticulate::import("pyBigWig", convert = FALSE)
files <- prior("direction_files.tsv")
probes <- list()
for (stage in c("P13", "adult")) {
    d <- peaks[timepoint == stage]
    for (condition in c("ctrl", "mut")) {
        suffix <- if (stage == "P13") paste0("P12_H3K27me3_", condition, ".bw") else
            paste0("H3K27me3", tools::toTitleCase(condition), ".bw")
        path <- files[basename(path) == suffix, path]
        reader <- pybw$open(path)
        i <- array_from_file(np$random$default_rng(7032L)$choice(nrow(d), 120L, replace = FALSE)) + 1L
        stopifnot(!anyDuplicated(i))
        direct <- vapply(i, function(k) {
            x <- array_from_file(reader$values(d$chrom[k], as.integer(d$start[k] - 1),
                                             as.integer(d$end[k]), numpy = TRUE))
            sum(x, na.rm = TRUE) / length(x)
        }, numeric(1))
        reader$close()
        observed <- d[[paste0("bw_", condition)]][i]
        probes[[paste(stage, condition)]] <- data.table(stage, condition, index = i, source_row = d$source_row[i],
                   direct, observed, difference = abs(direct - observed))
    }
}
probe <- rbindlist(probes)
write_precise(probe, "verification/contacts/33c_probes.tsv")
stopifnot(nrow(probe) == 480L, all(probe$difference <= 1e-7 + 1e-6 * abs(probe$observed)))
cat("Maximum direct base probe error", max(probe$difference), "\n")

# Compare the independent gain and loss rules to actual labels. Historical
# rows were archived as TSV. The first revised and later live CSVs differ
# in digest, so check them separately with the original 1e-12 + 1e-9 |x|.
csv <- "F4G_k27me3_pc1_by_cko_direction.csv"
current <- file.path(lab, "hic/cool/paper/Figure4_development/results", csv)
revised <- file.path(review, "live", csv)
check_versions <- list(first_revision = revised, current = current)
for (tag in names(check_versions)) {
    d <- fread(check_versions[[tag]])
    tests[[tag]] <- verify(bins[, direction := revised_direction], d, tag, bin_key, 1e-12, 1e-9)
    stopifnot(nrow(d) == 10233L, all(d$direction %in% c("up", "down")),
              all(d$direction != bins[d, on = bin_key, source_direction]))
}
tests[["comparison"]] <- verify(bins[, .(size = .N, median = median(PC1_ctrl)),
                  by = .(timepoint, direction = revised_direction)],
                  fread(file.path(review, "live/comparison.tsv")), "review medians", c("timepoint","direction"), 1e-15, 0)
archive <- fread(file.path(review, "live/verified.tsv"))[basename(live_path) == csv]
stopifnot(files[basename(path) == csv, sha256] == archive$archived_sha256,
          digest::digest(file = revised, algo = "sha256") == archive$live_sha256)
# Supporting checks from two scratch replays, if still available. The
# frozen snapshot and current CSV above do not depend on their retention.
for (run in c("test.tCDTvV1x", "test.vALnPzBX")) {
    path <- file.path(work, "scratch/audit_contacts", run, "investigations/contacts/results")
    if (!file.exists(file.path(path, "direction_files.tsv"))) next
    digests <- fread(file.path(path, "direction_files.tsv"))
    stopifnot(digests[basename(path) == csv, sha256] == archive$live_sha256)
    tests[[run]] <- verify(summaries[, source_direction := revised_direction],
        fread(file.path(path, "direction_summary.tsv")), run, summary_key)
}
write_comparisons(tests, "33c_direction.tsv")
