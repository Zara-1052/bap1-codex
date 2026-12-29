# From research/R run   Rscript verification/rna/check_14e.R
source("verification/rna/check_table.R")
files <- c("zhao_published_normal_transcripts.tsv.gz","zhao_published_normal_genes.tsv",
           "zhao_published_normal_bap1_metrics.tsv","zhao_published_normal_bap1_correlations.tsv","zhao_guide_table.tsv")
checks <- lapply(files,function(file) {
  compare_sheet(file.path("14_perturbations/tables",file),
                file.path("../investigations/perturbation_rna/results",file),file,
                atol = 1e-9,rtol = 1e-9,signed = c("published_effect","normal_d8_minus_d4"))
})
write_checks(do.call(rbind,checks),"verification/rna/14e.tsv")
