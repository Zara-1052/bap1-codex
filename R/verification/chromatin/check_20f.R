# Rscript verification/chromatin/check_20f.R from research/R
# Double-precision centered Pearson products use different accumulation
# orders. Allow 5e-11 for the normalized correlations and their gaps.
# Require all winners, next-best names, genotypes and dates exactly.
source("verification/chromatin/compare_tables.R")
out <- Sys.getenv("BAP1_FRAGMENT_OUTPUT","20_fragments/tables")
ref <- "../investigations/fragments/results"
assays <- c("H3K27acEarly", "H3K27acLate", "ATAC")
if (nzchar(Sys.getenv("BAP1_COUNT_ASSAY"))) assays <- Sys.getenv("BAP1_COUNT_ASSAY")
for (tag in assays) {
  f <- paste0(tag, "_track_match.tsv")
  compare_tables(paste0("20f_", tag, "_tracks"), file.path(out,f), file.path(ref,f),
                 c("sample","method","track"), c("pearson","residual"), atol = 5e-11)
  f <- paste0(tag, "_mapping.tsv")
  mapping <- fread(file.path(out,f))
  fields <- grep("_r$|_gap$", names(mapping), value = TRUE)
  compare_tables(paste0("20f_", tag, "_mapping"), mapping, file.path(ref,f), "sample", fields, 5e-11)
}
if (length(assays) == 3L)
  compare_tables("20f_centered", file.path(out, "residual_mapping.tsv"), file.path(ref,"residual_mapping.tsv"),
                 c("sample","method","panel"), c("expected_r","next_best_r"), 5e-11)
