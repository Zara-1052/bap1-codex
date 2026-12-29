# Rscript verification/external/check_44jk.R
# Use the original ten-digit release precision plus 2e-10 for the order
# of dot products. Per-summit weight comparison at 1e-12 absolute.
# Optimizer flags, modeled sets, signs and intervals are checked exactly.
source("verification/core/compare.R")
source("shared/formats.R")
tables <- "44_valleys/tables"
original <- "../investigations/valleys/results"
data.table::setDTthreads(1L)
base <- c("panel","subset","cut","model")
split <- c(base,"early","late")
keys <- list(conditional=c(base,"measure"),conditional_support=split,
  conditional_observations=c(split,"measure"),conditional_balance=c(split,"col"),
  conditional_omissions=c(split,"chrom"),conditional_weights=c(split,"x_index"))
ev <- list()
for (name in names(keys)) {
  assignment <- name=="conditional_weights"
  file <- paste0(name,".tsv.gz")
  x <- if (assignment) readRDS(file.path(tables,"conditional_weights.rds")) else read_tsv(file.path(tables,file))
  y <- if (assignment) read_parquet(file.path(original,"conditional_weights.parquet")) else read_tsv(file.path(original,file))
  stopifnot(!anyDuplicated(x[keys[[name]]]),!anyDuplicated(y[keys[[name]]]))
  exact <- c(keys[[name]],"n1","n0","n1_min","n1_max","n0_min","n0_max","weak","flagged_omit",
             "optimizer_ok","status","n_cov")
  decimal <- setdiff(names(y),exact)
  for (field in intersect(decimal,c("delta","difference","lo","hi","smallest","largest"))) {
    x[[paste0(field,"_sign")]] <- sign(x[[field]])
    y[[paste0(field,"_sign")]] <- sign(y[[field]])
  }
  ev[[name]] <- compare_tables(x,y,name,keys[[name]],decimal,atol=if (assignment) 1e-12 else 2e-10,
                                rtol=if (assignment) 0 else 5.1e-10)
}
save_comparison(do.call(rbind,ev),"verification/external/44jk.tsv")
