# From research/R in mariner_env   Rscript verification/rna/check_61aa.R
source("verification/rna/state_tables.R")
files <- c("distant.tsv","distant_ratios.tsv.gz","distant_outer.tsv.gz")
if (file.exists(file.path(archived61,"distant_proof.tsv.gz"))) files <- c(files,"distant_proof.tsv.gz")
stopifnot(file.exists(file.path(observed61,"distant_proof.tsv.gz"))==
          file.exists(file.path(archived61,"distant_proof.tsv.gz")))
write_checks(do.call(rbind,lapply(files,check61,fitted=TRUE)),"verification/rna/61aa.tsv")
