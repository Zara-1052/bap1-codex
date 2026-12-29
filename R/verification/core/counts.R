# Rscript verification/core/counts.R
# Compare every count before inspecting any estimate. The original NumPy
# archive has the same three axes. Retain its named library and field keys.
source("verification/core/compare.R")
source("shared/formats.R")
data.table::setDTthreads(1)
retained <- Sys.getenv("BAP1_RETAINED", "/data2/codex/work/retained")
tables <- "01_measurements/tables"
ref <- "../investigations/counts/results"
ids <- read_tsv(file.path(tables, "count_sources.tsv"))
changes <- read_tsv(file.path(tables, "fraction_mismatch.tsv.gz"))
eligible <- read_tsv(file.path(tables, "comparisons_by_chr.tsv"))
reference_hash <- read_tsv(file.path(ref, "aligned.tsv"))
adult_files <- ids[ids$sample_id %in% eligible$sample_id, ]
np <- reticulate::import("numpy", convert = FALSE)
pysam <- reticulate::import("pysam", convert = FALSE)
inputs <- setNames(lapply(adult_files$path, pysam$TabixFile), adult_files$sample_id)
array_checks <- extractions <- list()
for (chr in paste0("chr", 1:19)) {
  for (stage in c("P12", "adult")) {
    original <- file.path(retained, "quant", stage, paste0(chr, ".npz"))
    old <- read_npz(original)
    new <- readRDS(file.path("01_measurements/counts", stage, paste0(chr, ".rds")))
    stopifnot(identical(dim(new), dim(old$raw)),
              identical(dimnames(new)[[2]], old$sample_id),
              identical(dimnames(new)[[3]], old$fields))
    error <- abs(new - old$raw)
    if (any(error > 0)) print(head(which(error > 0, arr.ind = TRUE)))
    if (stage == "adult") stopifnot(digest::digest(original, algo = "sha256", file = TRUE) ==
                                    reference_hash$sha256[reference_hash$chrom == chr])
    array_checks[[paste(chr, stage)]] <- data.frame(chr, stage, values = length(error),
                                different = sum(error > 0), max_abs = max(error))
  }
  # Regenerate the archival PCG64 uniform sample without replacement and
  # the extra discrepancy sample. Their original draws were not stored.
  # Spot checks query +/-3 bases in the bgzip file and then require the
  # exact one-based position. All entries are also checked above.
  pos <- readRDS(file.path("01_measurements/sites", paste0(chr, ".rds")))$pos
  contig <- sub("chr", "", chr)
  rng <- np$random$default_rng(53202L + as.integer(contig))
  for (id in dimnames(new)[[2]]) {
    pick <- as.integer(reticulate::py_to_r(rng$choice(length(pos), 10L, replace = FALSE))) + 1L
    differing <- which(changes$sample_id == id & changes$chrom == chr)
    if (length(differing)) {
      n <- length(differing)
      draw <- as.integer(reticulate::py_to_r(rng$choice(n, min(n, 10L), replace = FALSE))) + 1L
      pick <- c(pick, match(changes$pos[differing[draw]], pos))
    }
    for (i in pick) {
      p <- pos[i]
      lines <- reticulate::iterate(inputs[[id]]$fetch(contig, p - 3L, p + 4L),
                                  function(z) reticulate::py_to_r(z), simplify = TRUE)
      direct <- integer(5)
      if (length(lines)) {
        rows <- do.call(rbind, strsplit(as.character(lines), "\t", fixed = TRUE))
        exact <- rows[as.integer(rows[, 2]) == p + 1L, , drop = FALSE]
        stopifnot(nrow(exact) <= 1)
        if (nrow(exact)) {
          stopifnot(exact[1, 1] == contig, exact[1, 8] == ".")
          direct <- as.integer(exact[1, c(4, 5, 3, 6, 7)])
        }
      }
      if (!all(direct == new[i, id, ])) stop(chr, " ", p, " ", id)
    }
    extractions[[paste(chr, id)]] <- data.frame(chrom = chr, sample_id = id,
                                                pos = pos[pick], disagreement_draw = seq_along(pick) > 10)
  }
  cat(chr, "all array elements and indexed queries checked\n")
}
invisible(lapply(inputs, function(x) x$close()))
full <- do.call(rbind, array_checks)
probes <- do.call(rbind, extractions)
data.table::fwrite(full, "verification/core/count_arrays.tsv", sep = "\t")
data.table::fwrite(probes, "verification/core/tabix.tsv", sep = "\t")
stopifnot(sum(full$different) == 0L)
print(aggregate(values ~ stage, full, sum))

# All decisions, counts, positions, identities, hashes and exclusions are
# exact. Allow 2e-13 absolute in percentage and correlation summaries due
# to decimal output and summation across up to 1.5 million records. Shift
# totals add small signed differences, allow 1e-9 point in an entire
# chromosome total (well below 1e-12 point per contributing position).
by_chr <- aggregate(pos ~ chrom + sample_id, probes, length)
names(by_chr)[3] <- "n_tabix"
adult <- merge(eligible, by_chr, by = c("chrom", "sample_id"))
summaries <- read_tsv(file.path(tables, "summaries.tsv"))
summaries <- merge(summaries, aggregate(n_tabix ~ sample_id, by_chr, sum), by = "sample_id")
p12 <- read_tsv(file.path(tables, "counts_P12_summary.tsv"))
qc_fields <- function(x) grep("_(pct|vendor|diff)$", names(x), value = TRUE)
checks <- rbind(
  compare_tables(adult_files, file.path(ref, "sources.tsv"), "adult_files"),
  compare_tables(file.path(tables, "counts_P12_by_chr.tsv"), "../results/core/counts_P12_by_chr.tsv",
                 "P12_counts", c("chrom", "sample_id"), "max_rounding", 2e-15),
  compare_tables(p12, "../results/core/counts_P12_summary.tsv", "P12_summary", "sample_id", qc_fields(p12), 2e-13),
  compare_tables(adult, file.path(ref, "comparisons_by_chr.tsv"), "adult_audit", c("chrom", "sample_id"),
                 c("mc_mad","hmc_mad","mc_max","hmc_max","r_mc","r_hmc"), 2e-13),
  compare_tables(summaries, file.path(ref, "summaries.tsv"), "adult_summary", "sample_id", qc_fields(summaries), 2e-13),
  compare_tables(changes, file.path(ref, "fraction_mismatch.tsv.gz"), "discrepancies", c("chrom", "sample_id", "pos")),
  compare_tables(file.path(tables, "aligned.tsv"), reference_hash[setdiff(names(reference_hash), "sha256")],
     "common_masks", "chrom", c("mc_shift_sum", "hmc_shift_sum", "mc_abs_sum", "hmc_abs_sum"), 1e-9))
save_comparison(checks, "verification/core/counts.tsv")
