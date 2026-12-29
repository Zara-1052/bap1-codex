# Rscript verification/external/check_51i.R
# The weighted terms sum over up to 1.5 million dyads per chromosome.
# Use 1e-10 + 2e-11 relative for long BLAS sums. The ratio table uses
# 10 digits. Require 1e-9 absolute or one displayed step and all signs.
source("verification/core/compare.R")
tables <- "51_dyads/tables"
ref <- "../investigations/dyads/results"
results <- list()
for (tag in c("composition_moments.tsv.gz","composition_location.tsv")) {
  x <- read_tsv(file.path(tables,tag))
  y <- read_tsv(file.path(ref,tag))
  key <- intersect(c("panel","window","chrom","split","weight","metric"),names(x))
  stopifnot(!anyDuplicated(x[key]),!anyDuplicated(y[key]))
  values <- setdiff(names(y),c(key,"n","sites"))
  location <- "metric" %in% names(y)
  results[[tag]] <- compare_tables(x,y,tag,key,values,if (location) 1e-9 else 1e-10,
                                                      if (location) 1e-9 else 2e-11)
  signs <- function(x) data.frame(x[key],sign(x[values]))
  results[[paste0(tag,"_signs")]] <- compare_tables(signs(x),signs(y),paste0(tag,"_signs"),key)
}
save_comparison(do.call(rbind,results),"verification/external/51i.tsv")
