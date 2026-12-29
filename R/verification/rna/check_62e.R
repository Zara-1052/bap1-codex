# From research/R in mariner_env   Rscript verification/rna/check_62e.R
source("verification/rna/mixture_tables.R")
write_checks(rbind(check62("rank_check.tsv"),check62("occupancy.tsv")),"verification/rna/62e.tsv")
