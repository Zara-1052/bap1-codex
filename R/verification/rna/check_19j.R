# From research/R run   Rscript verification/rna/check_19j.R
source("verification/rna/check_table.R")
ref <- "../investigations/long_genes/results"
out <- "19_long_genes/tables"
files <- list.files(ref,pattern = "^lab100_forecast_.*\\.tsv\\.gz$")
stopifnot(length(files) == 35L)
checks <- lapply(files,function(file) {
  cat(file,"\n")
  d <- readRDS(file.path(out,sub("\\.tsv\\.gz$","_unrounded.rds",file)))
  compare_sheet(d,file.path(ref,file),file,atol = 1e-9,rtol = 5.01e-10,
                signed = c("lo","hi","q2","gain","heldout_r2","rho"))
})
write_checks(do.call(rbind,checks),"verification/rna/19j.tsv")
