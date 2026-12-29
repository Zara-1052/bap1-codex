# From research/R in mariner_env   Rscript verification/rna/check_61n.R
source("verification/rna/state_tables.R")
files <- c("control_exchange.tsv.gz","control_limits.tsv","control_predictions.tsv","control_feasibility.tsv")
write_checks(do.call(rbind,lapply(files,check61,fitted=TRUE)),"verification/rna/61n.tsv")
