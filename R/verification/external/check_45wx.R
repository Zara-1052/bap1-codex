# Rscript verification/external/check_45wx.R
# Weighted split results were exported at 11 significant digits, the
# summaries at ten. Allow 5e-10 absolute for reductions and subtractions.
# All splits, omitted/retained group decisions, denominators and directions
# must agree exactly. Save the field and keys for any discrepancy.
source("verification/core/compare.R")
tables <- "45_acquisition/tables"
ref <- "../investigations/acquisition/results"
keys <- c("mode","definition","group","signal")
ev <- list()
for (name in c("outside_splits","outside")) {
  file <- paste0(name,".tsv.gz")
  x <- read_tsv(file.path(tables,file))
  y <- read_tsv(file.path(ref,file))
  splits <- name=="outside_splits"
  id <- c(keys,if (splits) c("early","late","sex") else c("against","measure"))
  count <- c("n","n_cg","n_chr","n_initial","n_min","n_max","all_min","all_max","splits")
  decimal <- setdiff(names(y),c(id,count))
  for (field in intersect(c("value","lo","hi","pilot","total_adult","total_interaction",
                               "hmc_adult","hmc_interaction"),decimal)) {
    x[[paste0(field,"_sign")]] <- sign(x[[field]])
    y[[paste0(field,"_sign")]] <- sign(y[[field]])
  }
  stopifnot(!anyDuplicated(x[id]),!anyDuplicated(y[id]))
  ev[[name]] <- compare_tables(x,y,name,id,decimal,atol=5e-10,rtol=if (splits) 5.1e-11 else 5.1e-10)
}
save_comparison(do.call(rbind,ev),"verification/external/45wx.tsv")
