# From research/R run   Rscript verification/rna/check_60h.R
source("verification/rna/check_table.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
checks <- lapply(c("lab_targets_sum.tsv","lab_targets_mod.tsv","lab_check.tsv","P12_target_profiles.tsv"),function(f) {
  compare_sheet(file.path(out,f),file.path(ref,f),f,key = "panel",signed = c("delta","lo","hi"))
})
write_checks(do.call(rbind,checks),"verification/rna/60h.tsv")
