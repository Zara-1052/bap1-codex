# From research/R in mariner_env   Rscript verification/rna/check_61i.R
source("verification/rna/state_tables.R")
profiles <- read61("normal_model.tsv.gz")
original <- read61("normal.tsv.gz",archived61)
checks <- list(compare_sheet(profiles,original,"model_input",atol=0,rtol=0),
               check61("single_exchange.tsv.gz",fitted=TRUE),check61("reference_ratios.tsv.gz",fitted=TRUE))
write_checks(do.call(rbind,checks),"verification/rna/61i.tsv")
