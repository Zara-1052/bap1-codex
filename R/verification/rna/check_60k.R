# From research/R run   Rscript verification/rna/check_60k.R
source("verification/rna/check_table.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
files <- c("P12_marker_profiles.tsv",as.vector(outer(c("reference_targets","reference_markers","lab_markers"),
                                                     c("_sum.tsv","_mod.tsv"),paste0)))
checks <- lapply(files,function(file) {
  key <- if (startsWith(file,"reference")) c("panel","type","half") else "panel"
  compare_sheet(file.path(out,file),file.path(ref,file),file,key,signed = c("delta","lo","hi"))
})
write_checks(do.call(rbind,checks),"verification/rna/60k.tsv")
