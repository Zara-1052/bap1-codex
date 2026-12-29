# From research/R in mariner_env   Rscript verification/rna/check_61ag2.R
source("verification/rna/state_tables.R")
write_checks(rbind(check61("reassigned_tests.tsv.gz",fitted=TRUE),
                   check61("reassigned_summary.tsv",fitted=TRUE)),"verification/rna/61ag2.tsv")
