# From research/R in mariner_env   Rscript verification/rna/check_61k.R
source("verification/rna/state_tables.R")
files <- c("absolute.tsv","absolute_weights.tsv.gz","absolute_profiles.tsv.gz","arithmetic.tsv.gz",
  "marker_feasibility.tsv")
checks <- lapply(files,check61,fitted=TRUE)
write_checks(do.call(rbind,checks),"verification/rna/61k.tsv")
