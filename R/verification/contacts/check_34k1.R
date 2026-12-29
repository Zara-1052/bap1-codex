# Rscript verification/contacts/check_34k1.R
# Verify membership in all ten cohorts, every saved forecast metric
# and every direction after resampling. Check all chromosome folds and
# draw identities separately with check_34k1_predictions.R.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
d <- as.data.table(read_parquet(file.path(axis_retained, "axis25.parquet")))[ncg >= 10]
eligibility <- readRDS(file.path(axis_tables, "axis25_eligibility.rds"))$eligible
old <- d[, .(chrom, start, end, all = TRUE, "100CG" = ncg >= 100, marked_AB = both & flip,
             no_ub = ub_bp == 0, non_genic = genes_bp == 0, no_CGI = islands_bp == 0,
             no_open = atac_bp == 0, near = near_n >= 10, far = far_n >= 10, distal = distal_n >= 10)]
checks <- list(
    memberships = check_columns(eligibility, old, "eligibility", c("chrom","start","end")),
    metrics = check_axis_table("axis25_models.tsv", c("cohort","outcome","model")),
    gains = check_axis_table("axis25_deltas.tsv", c("cohort","outcome","model1","model2")))
write_comparisons(checks, "34k1.tsv")
