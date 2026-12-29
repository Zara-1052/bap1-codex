# From research/R   Rscript verification/rna/check_63a.R
source("verification/rna/check_table.R")
x <- read.delim("63_chromatin_identity/tables/libraries.tsv")
old <- read.delim("../reviews/opus_audit/genotype_sweep_chromatin/libraries.tsv")
write_checks(compare_sheet(x,old,"sources"),"verification/rna/63a.tsv")
