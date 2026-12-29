# From research/R after replay_63_null.py   Rscript verification/rna/check_63n.R
source("verification/rna/check_table.R")
checks <- list()
for (name in c("atac_null","ring1b_null")) {
  new <- read.delim(file.path("63_chromatin_identity/null",paste0(name,".tsv.gz")))
  old <- read.delim(file.path("verification/rna/iterations/63_null",paste0(name,".tsv")))
  checks[[name]] <- compare_sheet(new,old,name,atol=0,rtol=0)
}
write_checks(do.call(rbind,checks),"verification/rna/63n.tsv")
