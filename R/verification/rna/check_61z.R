# From research/R in mariner_env   Rscript verification/rna/check_61z.R
source("verification/rna/state_tables.R")
files <- c("refit.tsv","refit_omissions.tsv.gz","ring_influence.tsv.gz")
write_checks(do.call(rbind,lapply(files,check61,fitted=TRUE)),"verification/rna/61z.tsv")
