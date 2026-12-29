# From research/R run   Rscript verification/rna/check_14fg.R
source("verification/rna/check_table.R")
labels <- c("sepp_bap1_correlations","sepp_bap1_directions","sepp_adjusted_published_sets",
            "sepp_bap1_candidates","normal_library_models","normal_library_scores")
checks <- lapply(labels,function(name) {
  file <- paste0(name,".tsv")
  compare_sheet(file.path("14_perturbations/tables",file),
                file.path("../investigations/perturbation_rna/results",file),name,
                atol = 1e-9,rtol = 1e-9,signed = c("mut_minus_ctrl","pearson","slope","logFC","bap1"))
})
write_checks(do.call(rbind,checks),"verification/rna/14fg.tsv")
