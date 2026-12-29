# From research/R run   Rscript verification/rna/check_16a.R
source("verification/rna/check_table.R")
files <- c("sample_manifest.tsv","sample_manifest_background.tsv")
checks <- lapply(files,function(file) {
  compare_sheet(file.path("16_external_rna/tables",file),
                file.path("../investigations/perturbation_rna/results",file),file,atol = 0,rtol = 0)
})
checks[[3]] <- compare_sheet("15_cell_identity/tables/zhao_subset.tsv",
  "../investigations/cell_identity/results/zhao_subset.tsv","zhao_subset",atol = 0,rtol = 0)
write_checks(do.call(rbind,checks),"verification/rna/16a.tsv")
