# Rscript verification/contacts/check_34l3.R
# Compare merged coordinates, child support, 20-split counts and all
# correlations. Keep the 33g3 tolerance for contact normalization and
# the ten-digit export allowance separate.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
x <- readRDS(file.path(axis_tables,"trans_axis_profile.rds"))
old <- as.data.table(read_parquet(file.path(axis_retained,"axis25.parquet"),
                             c("chrom","start","ncg")))[ncg >= 10]
old <- old[, .(n = .N), by = .(chrom,b100 = start %/% 100000L)][n >= 3]
key <- c("chrom","b100")
for (panel in c("replicates","pure_early")) {
    p <- as.data.table(read_parquet(file.path(axis_retained,"trans",paste0(panel,".parquet"))))
    stopifnot(!anyDuplicated(p, by = key))
    old <- merge(old,p,by = key)
}
checks <- list(
    inputs = check_columns(x,old,"joined input profiles",key,tolerance = 1e-12,exact = "n"),
    bins = check_axis_table("trans_axis_bins.tsv.gz", key, tolerance = 1e-12),
    pairs = check_axis_table("trans_axis_pairs.tsv",c("age","contact_measure","control","mutant"),tolerance = 1e-12),
    labels = check_axis_table("trans_axis_relabel.tsv",c("age","contact_measure","outcome"),tolerance = 1e-12))
write_comparisons(checks,"34l3.tsv")
