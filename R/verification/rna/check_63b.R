# From research/R   Rscript verification/rna/check_63b.R
source("verification/rna/check_table.R")
x <- read.delim("63_chromatin_identity/tables/bigwig_counts.tsv")
old <- read.delim("../reviews/opus_audit/genotype_sweep_chromatin/bigwig_counts.tsv")
write_checks(compare_sheet(x,old,"tracks",exact="unit"),"verification/rna/63b.tsv")
