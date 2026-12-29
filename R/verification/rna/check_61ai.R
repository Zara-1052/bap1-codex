# From research/R in mariner_env   Rscript verification/rna/check_61ai.R
source("verification/rna/state_tables.R")
source("verification/rna/state_weights.R")
files <- paste0("crossed",c(".tsv.gz","_fits.tsv","_support.tsv","_normal.tsv.gz","_ranges.tsv","_libraries.tsv"))
checks <- lapply(files,check61,fitted=TRUE)
checks$weights <- check_state_weights("crossed_weights",c("fit_id","group"),c("ids","weights"))
write_checks(do.call(rbind,checks),"verification/rna/61ai.tsv")
