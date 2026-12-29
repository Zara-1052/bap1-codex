# Rscript verification/chromatin/check_21d.R from research/R.
# Single-precision arm records contribute to double-precision summaries.
# Allow 3e-7 in score or effect units, consistent with two single-precision
# rounding units at 1. Require exact selection sizes, direction counts and
# sign of directional estimates. Correlations allow 1e-8, less than the
# rank step in even the largest panel. Inspect any rank-induced change.
source("verification/chromatin/compare_tables.R")
out <- "21_variant/tables"
ref <- "../investigations/asymmetry/results"
for (historical in c(FALSE, TRUE)) {
  source_dir <- if (historical) file.path(ref,"number_splits") else ref
  destination <- if (historical) file.path(out,"historical") else out
  id <- if (historical) "number" else "run"
  x <- fread(file.path(destination,"panel.tsv"))
  k <- c("reference","band","assay")
  compare_tables(paste0("21d_",id,"_split"),x,file.path(source_dir,"panel.tsv"),k,
                 setdiff(names(x),c("n",k)),atol=1e-8)
  exposure <- fread(file.path(destination,"oriented.tsv.gz"))
  key <- c("reference","band","population","selector","frac","outcome")
  numeric <- setdiff(names(exposure),c(key,"N","n","right","chrom","held_pos","held_neg","pos","neg"))
  compare_tables(paste0("21d_",id,"_oriented"),exposure,file.path(source_dir,"oriented.tsv.gz"),
                 key,numeric,atol=3e-7,thresholds=list(effect=0,held_mean=0,chrlo=0,chrhi=0,low=0,high=0))
}
