# From research/R run   Rscript verification/rna/check_14i.R
source("verification/rna/check_table.R")
files <- c("literature_candidate_effects.tsv","minto_zic_gene_mapping.tsv.gz","minto_zic_selected_genes.tsv",
           "minto_zic_selected_direction_metrics.tsv","minto_zic_selected_correlations.tsv",
           "minto_zic_library_models.tsv","minto_zic_specificity_gene_models.tsv","minto_zic_specificity_library_models.tsv")
checks <- lapply(files,function(file) {
  cat(file,"\n")
  compare_sheet(file.path("14_perturbations/tables",file),
                file.path("../investigations/perturbation_rna/results",file),file,hits = c("q","fdr"),
                atol = 1e-9,rtol = 1e-9,signed = c("mut_minus_ctrl","effect_A_minus_B","published_effect"))
})
write_checks(do.call(rbind,checks),"verification/rna/14i.tsv")
