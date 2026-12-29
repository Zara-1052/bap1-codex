# From research/R in mariner_env   Rscript verification/rna/check_61w.R
source("verification/rna/state_tables.R")
source("verification/rna/state_weights.R")
files <- paste0("age_",c("markers","normal_profiles","libraries","differences"),".tsv.gz")
checks <- lapply(files,check61,fitted=TRUE)
checks$weights <- check_state_weights("age_weights","fit",c("a","b","wa","wb"))
write_checks(do.call(rbind,checks),"verification/rna/61w.tsv")
