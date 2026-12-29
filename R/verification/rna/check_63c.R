# From research/R   Rscript verification/rna/check_63c.R
source("verification/rna/check_table.R")
observed <- read.delim("63_chromatin_identity/tables/bam_counts.tsv")
checks <- list()
for (name in c("bam_counts.tsv","bam_counts.partial.tsv")) {
  old <- read.delim(file.path("../reviews/opus_audit/genotype_sweep_chromatin",name),na.strings=c("NA",""))
  old$seconds <- NULL
  checks[[name]] <- compare_sheet(observed,old,name)
}
write_checks(do.call(rbind,checks),"verification/rna/63c.tsv")
