# Rscript verification/contacts/check_34t3.R
# Verify the five endpoint supports, four regional populations, all
# nested comparisons and the signs of their chromosome intervals.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
design <- readRDS(file.path(axis_tables,"joint_marks_design.rds"))
old <- as.data.table(read_parquet(file.path(axis_retained,"pilot_tests.parquet")))
reference <- old[, .(all = TRUE,marked = both,marked_AB = both & flip,other = !both)]
eligible <- old[, .(adult_total_response = is.finite(total),adult_fraction_response = is.finite(fraction),
                  emseq_CAC = is.finite(emseq_CAC),wgbs_CAC = is.finite(wgbs_CAC),wgc_delta_pool = is.finite(wgc_delta_pool))]
checks <- list(keys = check_columns(design$keys,old,"joint keys",fields = names(design$keys)),
    support = check_columns(design$observed,eligible,"DNA measurements"),
    context = check_columns(as.data.table(design$groups),reference,"mark populations"),
    scores = check_axis_table("joint_marks_models.tsv",c("context","model","outcome")),
    gains = check_axis_table("joint_marks_improvement.tsv",c("context","model1","model2","outcome")))
write_comparisons(checks,"34t3.tsv")
