# Rscript verification/chromatin/check_20e.R from research/R
# Ratios use full-precision panel means. Allow 2e-12 absolute error for
# sums and logs and 2e-10 for differences in t quantiles, least squares and
# machine rounding. Require the identical permutation denominator and
# check that the inferred integer tail count agrees on every comparison.
source("verification/chromatin/compare_tables.R")
out <- Sys.getenv("BAP1_FRAGMENT_OUTPUT","20_fragments/tables")
ref <- "../investigations/fragments/results"
assays <- c("H3K27acEarly","H3K27acLate","ATAC")
if (nzchar(Sys.getenv("BAP1_COUNT_ASSAY"))) assays <- Sys.getenv("BAP1_COUNT_ASSAY")
group <- c("numerator","denominator","method","metric")
for (tag in assays) {
  f <- paste0(tag,"_ratios.tsv.gz")
  compare_tables(paste0("20e_",tag,"_ratios"), file.path(out, f), file.path(ref, f),
                 c(group, "sample"), c("a","b","c","d","value"), 2e-12)
  f <- paste0(tag,"_effects.tsv")
  x <- fread(file.path(out, f))
  y <- fread(file.path(ref, f))
  for (d in list(x,y)) d[, tail_count := round(n_perm * p_perm)]
  compare_tables(paste0("20e_",tag,"_effects"), x, y, c(group, "adjust"),
                 c("delta","se","df","lo","hi","p","wt","mut","min_pair","max_pair","p_perm"),
                 2e-10, thresholds = list(delta=0, lo=0, hi=0, p=.05, p_perm=.05))
}
if (length(assays) == 3L)
  compare_tables("20e_interaction", file.path(out,"ac_interactions.tsv"), file.path(ref,"ac_interactions.tsv"),
                 c(group,"adjust"), c("early","adult","delta","se","df","lo","hi","p"),
                 2e-10, thresholds = list(delta=0, lo=0, hi=0, p=.05))
