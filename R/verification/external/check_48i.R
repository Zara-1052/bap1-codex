# Rscript verification/external/check_48i.R
source("verification/core/compare.R")
data.table::setDTthreads(1L)
ev <- list()
for (tag in c("source","inventory","subseries","supplements","sizes","cg_download")) {
  name <- paste0("nsd_",tag,".tsv")
  ev[[tag]] <- compare_tables(file.path("48_nsd/tables",name),
          file.path("../investigations/inside_genes/results",name),tag)
}
save_comparison(do.call(rbind,ev),"verification/external/48i.tsv")
