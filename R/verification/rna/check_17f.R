# From research/R run   Rscript verification/rna/check_17f.R
source("verification/rna/check_table.R")
out <- "17_introns/tables"
ref <- "../investigations/long_genes/results"
checks <- lapply(c("junction_counts.tsv.gz","junction_checks.tsv","junction_support.tsv.gz","junction_sources.tsv"),
  function(file) compare_sheet(file.path(out,file),file.path(ref,file),file,atol = 0,rtol = 0))
write_checks(do.call(rbind,checks),"verification/rna/17f.tsv")
