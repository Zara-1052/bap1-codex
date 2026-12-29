# From research/R in cleave run   Rscript verification/rna/check_16u.R
source("verification/rna/check_table.R")
out <- "16_external_rna/tables"
ref <- "../investigations/perturbation_rna/results"
checks <- list()
for (file in c("common.tsv.gz","bap1_correlations.tsv","bap1_library_signatures.tsv",
               "complete_case_unadjusted.tsv","robustness.tsv","covariance_contributions.tsv",
               "effect_deciles.tsv","heldout_prediction.tsv")) {
  label <- paste0("coverage_cross_assay_",file)
  a <- data.table::fread(file.path(out,label),data.table = FALSE,nThread = 1)
  b <- data.table::fread(file.path(ref,label),data.table = FALSE,nThread = 1)
  checks[[file]] <- compare_sheet(a,b,file,atol = 1e-9,rtol = 1e-9,hits = "pvalue",
     signed = c("pearson","ci_low","ci_high","mut_minus_ctrl","heldout_r2","fraction_net_covariance"))
}
write_checks(do.call(rbind,checks),"verification/rna/16u.tsv")
