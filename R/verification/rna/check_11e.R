# From research/R run   Rscript verification/rna/check_11e.R
source("verification/rna/check_table.R")
releases <- c("p12_tads","p12_early_modality")
sheets <- c(as.vector(outer(releases,c("_genotype_only_released_subset_genes",
                                      "_sex_adjusted_released_subset_genes"),paste0)),
            "p12_tads_sex_age_provisional_match_released_subset_genes",
            as.vector(outer(releases,paste0("_recovered_joint_", c("early_mut_vs_ctrl","ctrl_adult_vs_early",
                "genotype_age_interaction","adult_mut_vs_ctrl","library_factors")),paste0)))
checks <- do.call(rbind, lapply(sheets, function(name) {
  file <- paste0(name, ".tsv")
  compare_sheet(file.path("11_workbooks/tables",file), file.path("../investigations/rna/tables",file),
                name, atol = 1e-9, rtol = 1e-10)
}))
write_checks(checks, "verification/rna/11e.tsv")
