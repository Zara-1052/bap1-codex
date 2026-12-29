# From research/R in mariner_env   Rscript verification/rna/check_61ae.R
source("verification/rna/state_tables.R")
source("verification/rna/state_weights.R")
files <- c("cell_transfer.tsv","cell_reselection.tsv","cell_reselection_profiles.tsv.gz",
           "cell_reselection_libraries.tsv")
checks <- lapply(files,check61,fitted=TRUE)
checks$weights <- check_state_weights("cell_reselection_weights")
write_checks(do.call(rbind,checks),"verification/rna/61ae.tsv")
