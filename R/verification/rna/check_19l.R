# From research/R in mariner_env run   Rscript verification/rna/check_19l.R
source("verification/rna/check_table.R")
source("19_long_genes/regions.R")
out <- "19_long_genes/tables"
ref <- "../investigations/long_genes/results"
checks <- list()
for (name in c("reference_genes.tsv.gz","reference_correlations.tsv","baseline_pairs.tsv","baseline_pair_ids.tsv.gz",
               paste0(rep(c("complete","independent_CG"),each = 3),"_baseline",c(".tsv","_gain.tsv","_prediction.tsv.gz")))) {
  file <- paste0("lab100_",name)
  a <- if (grepl("prediction|reference_genes",name)) {
    readRDS(file.path(out,sub("\\.tsv.gz$","_unrounded.rds",file)))
  } else read_long(file.path(out,file))
  b <- read_long(file.path(ref,file))
  tolerance <- if (grepl("prediction",name)) 5.01e-9 else 1e-9
  checks[[name]] <- compare_sheet(a,b,name,atol = 1e-9,rtol = tolerance,
           signed = c("rho","r","gain","q2","lo","hi","effect_hmc","effect_mc"))
}
write_checks(do.call(rbind,checks),"verification/rna/19l.tsv")
