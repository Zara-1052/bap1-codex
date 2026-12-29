# From research/R run   Rscript verification/rna/check_19f.R
source("verification/rna/check_table.R")
source("19_long_genes/regions.R")
ref <- "../investigations/long_genes/results"
out <- "19_long_genes/tables"
checks <- list()
for (tag in c("lab100","lab25")) for (type in c("weights","balance","contrasts","libraries","groups")) {
  label <- paste(tag,type,sep = "_")
  file <- paste0(label,".tsv.gz")
  observed <- if (type == "balance") read_long(file.path(out,file)) else
      readRDS(file.path(out,paste0(label,"_unrounded.rds")))
  expected <- read_long(file.path(ref,file))
  signed <- if (type == "weights") names(observed)[-(1:5)] else c("estimate","lo","hi","chr_lo","chr_hi")
  checks[[label]] <- compare_sheet(observed,expected,label,atol = 1e-9,rtol = 1e-9,signed = signed)
}
write_checks(do.call(rbind,checks),"verification/rna/19f.tsv")
