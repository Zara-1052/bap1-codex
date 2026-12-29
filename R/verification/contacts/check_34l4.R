# Rscript verification/contacts/check_34l4.R
# Same held-chromosome model and interval criteria as 34k1.
source("verification/contacts/axis_comparison.R")
checks <- list(metrics = check_axis_table("trans_axis_models.tsv",c("method","model","outcome")),
    gains = check_axis_table("trans_axis_improvement.tsv",c("method","model1","model2","outcome")))
write_comparisons(checks,"34l4.tsv")
