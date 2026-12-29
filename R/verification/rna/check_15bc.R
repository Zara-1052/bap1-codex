# From research/R run   Rscript verification/rna/check_15bc.R
source("verification/rna/check_table.R")
files <- c("sepp_normal_development.tsv.gz","sepp_normalization.tsv",
           "sepp_specificity_donors.tsv.gz","sepp_specificity_samples.tsv",
           "sepp_specificity.tsv.gz","sepp_gene_reference.tsv.gz")
checks <- lapply(files,function(file) {
  cat(file,"\n")
  model <- grepl("normal|reference",file)
  compare_sheet(file.path("15_cell_identity/tables",file),
                file.path("../investigations/perturbation_rna/results",file),file,
                atol = if (model) 1e-9 else 1e-12,rtol = if (model) 1e-10 else 1e-12,
                hits = "FDR",signed = c("logFC","mean_log_difference"))
})
write_checks(do.call(rbind,checks),"verification/rna/15bc.tsv")
