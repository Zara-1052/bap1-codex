# From research/R in mariner_env   Rscript verification/rna/check_62h.R
source("verification/rna/mixture_tables.R")
files <- c("joint_profiles.tsv","joint_missing.tsv","independent_recovery.tsv","missing_dyads.tsv")
write_checks(do.call(rbind,lapply(files,check62,fitted=TRUE)),"verification/rna/62h.tsv")
