# From research/R in mariner_env   Rscript verification/rna/check_61o.R
source("verification/rna/state_tables.R")
files <- c("level_compatibility.tsv","level_weights.tsv","level_predictions.tsv","level_examples.tsv.gz")
write_checks(do.call(rbind,lapply(files,check61,fitted=TRUE)),"verification/rna/61o.tsv")
