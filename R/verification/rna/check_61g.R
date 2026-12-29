# From research/R in mariner_env   Rscript verification/rna/check_61g.R
source("verification/rna/state_tables.R")
checks <- list(check61("element_signs.tsv"),
               check61("regional_counts.tsv",fitted=TRUE),check61("recurrence.tsv",fitted=TRUE))
write_checks(do.call(rbind,checks),"verification/rna/61g.tsv")
