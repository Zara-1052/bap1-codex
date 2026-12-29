# From research/R in mariner_env   Rscript verification/rna/check_61ah.R
source("verification/rna/state_tables.R")
files <- paste0("opposite",c(".tsv","_libraries.tsv","_profiles.tsv.gz","_reference.tsv","_chromosomes.tsv",
  "_source.tsv","_bounds.tsv"))
checks <- lapply(files,check61,fitted=TRUE)
write_checks(do.call(rbind,checks),"verification/rna/61ah.tsv")
