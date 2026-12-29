# From research/R run   Rscript verification/rna/check_14h.R
source("verification/rna/check_table.R")
labels <- as.vector(outer(c("gene_models","library_models","library_scores"),
                          c("","_verified","_parent_id","_strict"),paste0))
checks <- lapply(labels,function(name) {
  file <- paste0("specificity_adjusted_",name,".tsv")
  compare_sheet(file.path("14_perturbations/tables",file),
                file.path("../investigations/perturbation_rna/results",file),file,
                atol = 1e-9,rtol = 1e-9,signed = c("mut_minus_ctrl","effect_A_minus_B"))
})
write_checks(do.call(rbind,checks),"verification/rna/14h.tsv")
