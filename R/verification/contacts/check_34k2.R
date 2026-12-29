# Rscript verification/contacts/check_34k2.R
# Genotype effects use QR at fixed sex and batch. Allow 1e-11 absolute
# for differences from least squares via SVD. The decision at 0.05 and
# the sign of each confidence endpoint must remain unchanged.
source("verification/contacts/axis_comparison.R")
samples <- c("U","P","measurement")
splits <- c("batch","u_half","pc_pair")
checks <- list(
    libraries = check_axis_table("axis_grid_samples.tsv", c(samples,"sample"), "batch", tolerance = 1e-12),
    intervals = check_axis_table("axis_grid_models.tsv", samples, tolerance = 1e-11, signs = c("lo","hi","mean_shift")),
    stages = check_axis_table("axis_stage.tsv", c("outcome_stage","predictor"), tolerance = 1e-12),
    models = check_axis_table("axis_split_models.tsv", c(splits,"model1","model2","outcome")),
    ranks = check_axis_table("axis_split_ranks.tsv", c(splits,"measurement"), tolerance = 1e-12))
rejections <- function(dir) {
    x <- fread(file.path(dir, "axis_grid_models.tsv"))
    x[, .(U,P,measurement,significant = p < .05)]
}
checks$decisions <- check_columns(rejections(axis_tables), rejections(axis_prior), "nominal tests", samples)
write_comparisons(checks, "34k2.tsv")
