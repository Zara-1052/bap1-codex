# Rscript verification/contacts/check_34v23.R
# Verify all masks and quantile assignments against qcut. Compare
# aggregated chromosome sums to 1e-10 plus 5e-10 relative for the
# ten-digit export. Every event and resampling support count is exact.
source("verification/contacts/axis_comparison.R")
source("34_regional/mark_context.R")
old <- as.data.table(read_parquet(file.path(axis_retained,"context25.parquet")))
groups <- readRDS(file.path(axis_tables,"k36_groups.rds"))
pd <- reticulate::import("pandas",convert = FALSE)
cut <- function(x) as.integer(array_from_file(pd$qcut(pd$Series(x),5L,labels = FALSE)$to_numpy())) + 1L
specs <- context_partitions()
checks <- list()
for (name in names(specs)) {
    x <- if (name == "masked") old[full_n >= 10L & kept_bp >= 12500L] else old
    fields <- specs[[name]]
    reference <- data.table(x[, ..bed_keys],k = cut(x[[fields[2]]]),u = cut(x[[fields[1]]]))
    checks[[name]] <- check_columns(groups[[name]],reference,name)
}
checks$grid <- check_axis_table("k36_grid.tsv",c("spec","k","u","outcome"),
        c("count","n_pos","n_gain_1","n_loss_1"),tolerance = 1e-12)
checks$contrast <- check_axis_table("k36_effects.tsv",c("spec","outcome"),tolerance = 1e-11,
                                     signs = c("difference","chrom_low","chrom_high"))
checks$chrom <- check_axis_table("k36_grid_chrom.tsv.gz",c("spec","outcome","k","u","chrom"),tolerance = 1e-10)
checks$groups <- check_axis_table("k36_unadjusted_groups.tsv",c("n_quantiles","group","outcome"),
                      c("gain_1","n_boot","gain_nboot"),tolerance = 1e-11)
checks$main <- check_axis_table("k36_unadjusted.tsv",c("n_quantiles","outcome"),"n_boot",tolerance = 1e-11,
                                  signs = c("value","low","high"))
write_comparisons(checks,"34v23.tsv")
