# From research/R run   Rscript verification/rna/check_60m.R
source("verification/rna/check_table.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
files <- c("atac_reference_summary.tsv","atac_sex_batch_differences.tsv","atac_genotype_flips.tsv",
           "contrast_ranges_sum.tsv","contrast_ranges_mod.tsv","mixture_exchange_sum.tsv","mixture_exchange_mod.tsv")
checks <- lapply(files,function(file) {
  compare_sheet(file.path(out,file),file.path(ref,file),file,signed = c("delta","lo","hi","core","flank"))
})
write_checks(do.call(rbind,checks),"verification/rna/60m.tsv")
