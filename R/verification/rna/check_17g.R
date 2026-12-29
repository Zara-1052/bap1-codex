# From research/R run   Rscript verification/rna/check_17g.R
source("verification/rna/check_table.R")
out <- "17_introns/tables"
ref <- "../investigations/long_genes/results"
checks <- list()
for (name in c("genes","deciles","effects","libraries","ranks")) {
  file <- paste0("gradient_",name,if (name == "ranks") ".tsv" else ".tsv.gz")
  x <- if (name == "ranks") read_check(file.path(out,file)) else
    readRDS(file.path(out,sub("\\.tsv\\.gz$","_unrounded.rds",file)))
  y <- read_check(file.path(ref,file))
  tol <- switch(name,genes = 5.01e-9,deciles = 5.01e-9,ranks = 1e-12,5.01e-10)
  checks[[name]] <- compare_sheet(x,y,name,atol = 1e-12,rtol = tol,hits = "padj",
                          signed = c("intronic_ratio","estimate","lo","hi","intronic_total"))
}
write_checks(do.call(rbind,checks),"verification/rna/17g.tsv")
