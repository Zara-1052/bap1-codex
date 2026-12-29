# Rscript verification/contacts/check_34n2.R
# Exact eligibility and support. Allow 1e-12 for means plus 5e-10
# relative only when comparing the ten-digit source summaries.
source("verification/contacts/axis_comparison.R")
source("shared/formats.R")
old <- read_parquet(file.path(axis_retained,"pilot_tests.parquet"))
new <- readRDS(file.path(axis_tables,"pilot_tests.rds"))
coordinates <- c("chrom","start","end")
strict <- c("uq","pq","kq","ncg","wgc_n_pool","wgc_n_common")
checks <- list(
    bins = check_columns(new, old, "all pilot bins", coordinates, tolerance = 1e-12, exact = strict),
    subset = check_axis_table("pilot_marked_AB.tsv.gz", coordinates, strict, tolerance = 1e-12),
    cells = check_axis_table("pilot_grid.tsv", c("uq","pq"), c("n_wgbs","n_cpg"), tolerance = 1e-12),
    groups = check_axis_table("pilot_groups.tsv", c("group","sample","assay"), "n_sites", tolerance = 1e-12),
    contrasts = check_axis_table("pilot_contrasts.tsv", c("contrast","min_shared","sample","assay"),
                       c("n_bins1","n_bins2","n_sites1","n_sites2"), tolerance = 1e-12,
                       signs = c("delta","weighted_delta")))
write_comparisons(checks, "34n2.tsv")
