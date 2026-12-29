# From research/R after the connected 19p pass run   Rscript verification/rna/check_19p_connection.R
source("verification/rna/check_table.R")
out <- "19_long_genes/four_group"
connected <- file.path(out,"connected")
stopifnot(identical(readRDS(file.path(out,"designs.rds")),readRDS(file.path(connected,"designs.rds"))))
checks <- lapply(c("gene_weights.tsv","four_rna_L1.tsv","four_rna_check.tsv","library_scores.tsv"),function(file) {
  compare_sheet(file.path(connected,file),file.path(out,file),file,atol = 1e-9,rtol = 1e-9,
    signed = c("estimate","lo","hi","adult_held","P11_P12","adult_minus_early","lowM_lowK","lowM_highK","highM_lowK","highM_highK"))
})
write_checks(do.call(rbind,checks),"verification/rna/19p_connection.tsv")
