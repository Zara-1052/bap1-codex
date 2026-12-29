# Rscript verification/external/check_54a.R
source("verification/core/compare.R")
checks <- list()
for (file in c("gu_control_file","gu_sequencing","gu_ena","gu_cortex_checked","gu_cortex_sources")) {
  f <- sub("_sources","_checked",file)
  x <- read_tsv(file.path("54_tissue/tables",paste0(f,".tsv")))
  y <- read_tsv(file.path("../investigations/sequence/results",paste0(file,".tsv")))
  if (file=="gu_cortex_sources") x$sha256 <- NULL
  checks[[file]] <- compare_tables(x,y,file)
}
save_comparison(do.call(rbind,checks),"verification/external/54a.tsv")
