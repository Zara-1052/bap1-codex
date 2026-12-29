# From research/R in mariner_env   Rscript verification/rna/check_61v.R
source("verification/rna/state_tables.R")
write_checks(rbind(check61("proof_checks.tsv",fitted=TRUE),check61("proof_values.tsv.gz",fitted=TRUE)),
             "verification/rna/61v.tsv")
