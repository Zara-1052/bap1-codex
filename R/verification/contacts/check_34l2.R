# Rscript verification/contacts/check_34l2.R
# Verify all held-out tests and directions under the 34k1 ridge limits.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
x <- readRDS(file.path(axis_tables,"age_design.rds"))$cohorts
y <- as.data.table(read_parquet(file.path(axis_retained,"axis25.parquet")))[ncg >= 10L]
old <- y[, .(chrom,start,end,all = TRUE, genic = genes_bp > 0L, intergenic = genes_bp == 0L,
    persistent_me3 = both, marked_AB = both & flip, never_me3 = never, unmarked_AB = never & flip, non_switch = !flip)]
checks <- list(
    eligibility = check_columns(x,old,"age populations",c("chrom","start","end")),
    metrics = check_axis_table("age_models.tsv", c("cohort","model","outcome")),
    changes = check_axis_table("age_model_gains.tsv", c("cohort","model1","model2","outcome")),
    separate = check_axis_table("age_independent_baseline.tsv", c("test_batch","control_batch","model1","model2","outcome")))
write_comparisons(checks,"34l2.tsv")
