# From research/R in mariner_env   Rscript verification/rna/check_61y.R
source("verification/rna/state_tables.R")
source("verification/rna/state_weights.R")
files <- c("age_direct.tsv.gz","age_direct_libraries.tsv.gz","age_direct_profiles.tsv.gz","age_direct_comparisons.tsv")
checks <- lapply(files,check61,fitted=TRUE)
checks$weights <- check_state_weights("age_direct_weights")
write_checks(do.call(rbind,checks),"verification/rna/61y.tsv")
