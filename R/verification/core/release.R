# Rscript verification/core/release.R
source("verification/core/compare.R")
# Only the means allow text rounding. All counts, release keys, source
# hashes and deviations implied by the QC means must match exactly.
audit <- function(name, keys, continuous = character()) {
  file <- paste0(name, ".tsv")
  compare_tables(file.path("01_measurements/tables", file),
                 file.path("../investigations/counts/results", file), name, keys, continuous, 1e-13)
}
checks <- rbind(audit("previous_coverage", c("source", "sample_id"), "mean"),
                audit("coverage_ledger", c("contig", "sample_id")),
                audit("coverage_ledger_other", c("contig", "sample_id")),
                audit("source_check", "sample_id"), audit("source_check_packed", "sample_id"))
save_comparison(checks, "verification/core/release.tsv")
