# From research/R in mariner_env   Rscript verification/rna/check_61f.R
source("verification/rna/state_tables.R")
id <- c("table","assay","mode","split","subset")
checks <- list(check61("source_libraries.tsv.gz",key=c(id,"name")),
               check61("source_effects.tsv.gz",key=c(id,"name"),fitted=TRUE),
               check61("source_ratios.tsv.gz",key=c(id,"first","comparison"),fitted=TRUE))
write_checks(do.call(rbind,checks),"verification/rna/61f.tsv")
