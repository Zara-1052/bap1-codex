# Rscript verification/contacts/check_34v4.R
# Use the same 1e-9 regression and 5e-10 relative text tolerances as
# 34k1. Match each jointly observed row and every sign.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
old <- as.data.table(read_parquet(file.path(axis_retained,"context25.parquet")))
settings <- readRDS(file.path(axis_tables,"k36_interaction_designs.rds"))
checks <- list(models = check_axis_table("k36_interaction_models.tsv",c("source","outcome","model")),
     gains = check_axis_table("k36_interaction_tests.tsv",c("source","outcome","model1","model2")))
for (name in names(settings)) {
    fit <- settings[[name]]
    ref <- if (name == "masked") old[full_n >= 10L & kept_bp >= 12500L] else old
    ref[, used := Reduce("&",lapply(.SD,is.finite)),.SDcols = fit$outcomes]
    checks[[name]] <- check_columns(cbind(fit$keys,used = fit$used),ref,name,fields = c("chrom","start","end","used"))
}
write_comparisons(checks,"34v4.tsv")
