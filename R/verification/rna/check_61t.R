# From research/R in mariner_env   Rscript verification/rna/check_61t.R
source("verification/rna/state_tables.R")
experiments <- strsplit(Sys.getenv("ATAC_PAIRED","primary,sensitivity"),",")[[1]]
for (experiment in experiments) {
  files <- paste0("paired_",experiment,c(".tsv","_observations.tsv.gz","_outer.tsv.gz","_proof.tsv.gz"))
  checks <- lapply(files,check61,fitted=TRUE)
  write_checks(do.call(rbind,checks),paste0("verification/rna/61t_",experiment,".tsv"))
}
