# Rscript verification/chromatin/check_21i.R from research/R
# Every fold has the same held chromosome, competing terms, marks and
# targets. Require exact sample sizes, counts of better chromosomes and
# direction of increments. The analytical predictions are checked against
# augmented QR at 25 and 400 kb in section 21i.
#
# Double cross-products of float32 measurements lead to small discrepancies
# when solving correlated models. Use the archived primary-fit criterion
# 1e-8 absolute plus 1e-7 relative for Q², with 5e-7 absolute for slopes
# and the original direct-fit bound 1e-7 + 5e-7 relative for raw errors.
# Correlations permit 1e-8 for a rounding-level tie on the ranked scale.
source("verification/chromatin/compare_tables.R")
out <- "21_variant/tables"
ref <- "../investigations/asymmetry/results"
keys <- c("arm_kb","chip","dna","model","mark","target")
fit_fields <- c("baseline","full","first","first_low","first_high","last","last_low","last_high")
slopes <- c("first_sign","last_sign")
raw_fields <- c("zero_error","base_error","full_error","omit_error","add_error")
beta <- c("joint_coefficient","coefficient")
for (historical in c(FALSE,TRUE)) {
  label <- if (historical) "number" else "run"
  expected <- if (historical) file.path(ref,"number_splits") else ref
  measured <- if (historical) file.path(out,"historical") else out
  a <- fread(file.path(measured,"grid_correlations.tsv"))
  b <- fread(file.path(expected,"grid_correlations.tsv"))
  compare_tables(paste0("21i_",label,"_correlations"),a,b,c("arm_kb","assay"),
                 setdiff(names(a),c("arm_kb","assay","n")),1e-8)
  a <- fread(file.path(measured,"grid_prediction.tsv.gz"))
  b <- fread(file.path(expected,"grid_prediction.tsv.gz"))
  keep <- c(keys,"n","positive",fit_fields)
  compare_tables(paste0("21i_",label,"_fits"),a[,..keep],b[,..keep],keys,fit_fields,1e-8,1e-7,
                 thresholds=list(first=0,last=0,first_low=0,first_high=0,last_low=0,last_high=0))
  keep <- c(keys,slopes)
  compare_tables(paste0("21i_",label,"_slopes"),a[,..keep],b[,..keep],keys,slopes,5e-7)
  a <- fread(file.path(measured,"grid_heldout.tsv.gz"))
  b <- fread(file.path(expected,"grid_heldout.tsv.gz"))
  keep <- c(keys,"chrom",raw_fields)
  compare_tables(paste0("21i_",label,"_errors"),a[,..keep],b[,..keep],c(keys,"chrom"),raw_fields,1e-7,5e-7)
  keep <- c(keys,"chrom",beta)
  compare_tables(paste0("21i_",label,"_coefficients"),a[,..keep],b[,..keep],c(keys,"chrom"),beta,5e-7)
  direct <- fread(file.path(measured,"grid_direct.tsv"))
  stopifnot(all(direct$gap <= 1e-7 + 5e-7 * abs(direct$from_gram)))
  print(direct[, .(n=.N,worst=max(gap)),by=.(model,arm_kb)])
}
