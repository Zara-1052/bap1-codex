# From research/R in mariner_env   Rscript verification/rna/check_61h.R
source("verification/rna/state_tables.R")
write_checks(rbind(check61("source_panel_check.tsv"),check61("opposite_leverage.tsv.gz",fitted=TRUE)),
             "verification/rna/61h.tsv")
