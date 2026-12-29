# Rscript verification/contacts/check_66s123.R
# Compare all six original regression summaries, exact selection,
# per-signal ranks and standardized fits. QR and penalized estimates
# use 1e-10 absolute plus 1e-10 relative tolerance. AIC/BIC are large.
source("verification/contacts/compare.R")
out <- "66_noncg/tables/legacy62"
lab <- "/data2/codex/repos/mariner_hi-c/biomodal/downstream/plots/visualizations/tables"
historical <- function(type) fread(file.path(lab,paste0("62_",type,".tsv")))
combined <- read.delim(file.path(lab,"62_model_comparison_summary.tsv"),fill = TRUE,quote = "",check.names = FALSE)
combined <- combined[combined$model != "",-10L]
stopifnot(nrow(combined) == 6L)
models <- fread(file.path(out,"models.tsv"))
stats <- fread(file.path(out,"standardized.tsv"))
partition <- fread(file.path(out,"partition.tsv"))
lasso <- fread(file.path(out,"lasso_features.tsv"))
reference <- historical("lasso_selected_features")
for (name in c("binding_coef_1se","binding_coef_min","diff_coef_1se")) {
    stopifnot(identical(sign(lasso[[name]]),sign(reference[[name]])))
}
result <- fread(file.path(out,"residual_chromatin.tsv"))
original <- historical("residual_chromatin_regression")
stopifnot(all(abs(result$rho - original$rho) < 1e-13),all((result$p_value < .05) == (original$p_value < .05)))
variant <- fread(file.path(out,"variants.tsv"))
stopifnot(max(abs(variant$integration_change)) < 1e-12, all(abs(variant$original - combined$r_squared) < 1e-12))
write_comparisons(list(
    check_columns(models,combined,"six lab models",c("type","model"),tolerance = 1e-10,relative = 1e-10,exact = "n"),
    check_columns(partition[version == "laboratory"],historical("variance_partition"),"partition",c("type","component"),tolerance = 1e-12),
    check_columns(stats[analysis == "binding"],historical("standardized_coefficients"),"standardized", "predictor",tolerance = 1e-10,relative = 1e-10),
    check_columns(lasso,reference,"lasso", "predictor",tolerance = 1e-10,relative = 1e-10),
    check_columns(result,original,"residual Spearman","mark",tolerance = 1e-13,relative = 1e-10)
),"66s123.tsv")
