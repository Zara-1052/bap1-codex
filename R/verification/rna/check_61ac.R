# From research/R in mariner_env   Rscript verification/rna/check_61ac.R
source("verification/rna/state_tables.R")
files <- c("anchor_order.tsv","common_support.tsv","cell_balance.tsv","cell_contributions.tsv.gz")
checks <- lapply(files,check61)
x <- read61("cell_contributions_model.tsv.gz")
y <- read61("cell_contributions.tsv.gz",archived61)
stopifnot(identical(names(x),names(y)))
checks$weights <- compare_sheet(x,y,"cell model values",atol=0,rtol=0)
write_checks(do.call(rbind,checks),"verification/rna/61ac.tsv")
