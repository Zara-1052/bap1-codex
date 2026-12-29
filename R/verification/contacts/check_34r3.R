# Rscript verification/contacts/check_34r3.R
# Same chromosome solve and interval conventions as 34k1.
source("verification/contacts/axis_comparison.R")
checks <- list(models = check_axis_table("rna_adjust_models.tsv",c("cohort","outcome","model")),
    gains = check_axis_table("rna_adjust_gains.tsv",c("cohort","outcome","model1","model2")),
    residual = check_axis_table("rna_adjust_residual.tsv",c("cohort","adjustment","x","outcome"),
                    signs = c("raw_rho","residual_rho","residual_r")))
write_comparisons(checks,"34r3.tsv")
