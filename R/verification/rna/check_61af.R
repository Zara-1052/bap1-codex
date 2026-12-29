# From research/R in mariner_env   Rscript verification/rna/check_61af.R
source("verification/rna/state_tables.R")
files <- paste0("cell_model",c(".tsv","_proof.tsv.gz","_ratios.tsv.gz","_outer.tsv.gz","_projection.tsv"))
write_checks(do.call(rbind,lapply(files,check61,fitted=TRUE)),"verification/rna/61af.tsv")
