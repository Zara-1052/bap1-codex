# From research/R   Rscript verification/rna/check_62m.R
source("verification/rna/mixture_tables.R")
values <- read62("independent_levels.tsv")
stopifnot(nrow(values)==272L,max(abs(values$difference))<1e-5)
write_checks(check62("verified.tsv"),"verification/rna/62m.tsv")
