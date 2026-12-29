# From research/R run   Rscript verification/rna/check_60a.R
source("verification/rna/check_table.R")
out <- "60_composition/tables"
ref <- "../investigations/composition/results"
checks <- lapply(c("atlas_series.tsv","CB_cells.tsv.gz","reference_manifest.tsv"),function(file) {
  compare_sheet(file.path(out,file),file.path(ref,file),file)
})
write_checks(do.call(rbind,checks),"verification/rna/60a.tsv")
