# Rscript verification/core/support.R
source("verification/core/compare.R")
source("shared/formats.R")
folder <- "05_support/tables"
ref <- "../investigations/evoc_support/results"
retained <- file.path(Sys.getenv("BAP1_RETAINED", "/data2/codex/work/retained"), "evoc_support")
# All membership and coverage fields are exact. Percentages may differ by
# 1e-12 percentage point after text export and averaging up to 11084 sites.
audit <- function(file, keys = NULL, estimates = character()) {
  compare_tables(file.path(folder, file), file.path(ref, file), file, keys, estimates, 1e-12)
}
checks <- rbind(
  audit("source_files.tsv"), audit("patch_placements.tsv"), audit("by_chrom.tsv"),
  audit("overview.tsv"), audit("patches.tsv.gz"), audit("long_gaps.tsv"),
  audit("gaps.tsv"), audit("per_library.tsv.gz"), audit("patch_features.tsv.gz"),
  audit("focus.tsv"), audit("tabix.tsv"), audit("pilot.tsv", c("key","sample"), c("own","shared")),
  audit("reference_evidence.tsv"), audit("locus_plot.tsv.gz", c("gene","sample","start"), "pct"),
  audit("incomplete_genes.tsv.gz"), audit("interval_scope.tsv", c("unit","direction","panel","positions")))
current <- readRDS(file.path(folder, "intervals.rds"))
old <- read_parquet(file.path(retained, "intervals.parquet"))
# The dataframe concatenation across genes and peaks can store bools as
# object columns. Require explicit one-to-one recovery of each truth value.
for (field in c("in_evoC","overlap_gap","clean")) {
  if (is.list(old[[field]])) old[[field]] <- vapply(old[[field]], function(x)
     if (!length(x) || is.na(x)) NA else as.logical(x), TRUE)
}
checks <- rbind(checks, compare_tables(current, old, "all_intervals"))
save_comparison(checks, "verification/core/support.tsv")
