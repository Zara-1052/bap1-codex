# From research/R run   Rscript verification/rna/check_19n.R
source("verification/rna/check_table.R")
out <- "19_long_genes/tables"
ref <- "../investigations/long_genes/results"
keys <- c("kind","cut","offset","control","target","metric")
checks <- lapply(c("effects","libraries"),function(type) {
  name <- paste0("relative_",type)
  x <- readRDS(file.path(out,paste0(name,"_unrounded.rds")))
  y <- read_check(file.path(ref,paste0(name,".tsv.gz")))
  key <- if (type == "libraries") c(keys,"sample") else keys
  compare_sheet(x,y,name,key,atol = 1e-9,rtol = 1e-9,
                signed = c("delta","lo","hi","genomic_lo","genomic_hi","score"))
})
write_checks(do.call(rbind,checks),"verification/rna/19n.tsv")
