# Rscript verification/dna/released.R
source("verification/core/compare.R")
org <- "../investigations/spatial/legacy"
out <- "06_reported_regions/tables"
branch <- "06_reported_regions/historical"
checks <- list()
# Identical 12-significant-digit exports with <8e-15 relative allowance
# for binary conversion. Preserves zeros and small P values.
for (key in c("P12_genes", "P12_peaks", "adult_genes", "adult_peaks")) {
  file <- paste0(key, ".tsv.gz")
  b <- read_tsv(file.path(org, file))
  decimal <- setdiff(names(b)[vapply(b, is.double, TRUE)], c("start","end","num_contexts"))
  checks[[key]] <- compare_tables(file.path(branch, file), b, key, numeric_fields = decimal, rtol = 8e-15)
  settings <- paste0(key, "_commands.json")
  stopifnot(identical(jsonlite::read_json(file.path(org, settings)), jsonlite::read_json(file.path(out, settings))))
}
checks$hashes <- compare_tables(file.path(out, "sources.tsv"), file.path(org, "sources.tsv"), "sources", "file")
# Summary fractions and rank correlations permit 1e-12 absolute for
# summation and averaging. Inverting the tails of a noncentral discrete
# distribution uses different numerical algorithms in R and SciPy. Use
# 1e-8 absolute for conditional odds and their limits, below display precision.
checks$genes <- compare_tables(file.path(out, "legacy_genes.tsv"), file.path(org, "legacy_genes.tsv"),
                              "genes", c("stage", "mode"), c("median_dmc", "median_dhmc"), 1e-12)
checks$peaks <- compare_tables(file.path(out, "legacy_peaks.tsv"), file.path(org, "legacy_peaks.tsv"),
                              "peaks", c("stage", "mode", "mark", "group"),
                              c("mean","median","p10","p90","median_coverage","rho"), 1e-12)
checks$odds <- compare_tables(file.path(out, "legacy_odds.tsv"), file.path(org, "legacy_odds.tsv"),
                              "odds", c("stage","mode","mark","group","sign","sig"),
                              c("odds","low","high"), 1e-8)
save_comparison(do.call(rbind, checks), "verification/dna/released.tsv")
