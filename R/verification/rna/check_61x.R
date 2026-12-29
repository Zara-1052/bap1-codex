# From research/R in mariner_env   Rscript verification/rna/check_61x.R
source("verification/rna/state_tables.R")
source("verification/rna/state_weights.R")
files <- c("age_overlap.tsv","age_disjoint.tsv","age_disjoint_libraries.tsv")
checks <- lapply(files,check61,fitted=TRUE)
checks$weights <- check_state_weights("age_disjoint_weights",c("train","normal_test","early_half","target"))
write_checks(do.call(rbind,checks),"verification/rna/61x.tsv")
