# Rscript verification/contacts/check_38m12.R
# Exact keys, coordinates, occupancy, appearance order and all selected
# intervals. Allow 1e-10 for molecular means and RNA fold changes, plus
# 5.01e-12 relative for 12-digit mirror_checks.tsv. Explicit error limits
# are for residual summation after the same integer site assignment.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- gene_table_dir
ref <- "../reviews/synthesis_gene_check/results"
checks <- list()
for (file in c("mirror_anchors.tsv.gz", "mirror_pairs.tsv.gz", "mirror_support.tsv", "mirror_checks.tsv")) {
    a <- fread(file.path(out, file))
    b <- fread(file.path(ref, file))
    if (file == "mirror_checks.tsv") {
        checks[[file]] <- check_columns(a, b, file, c("chrom", "peak"), tolerance = 1e-10, relative = 5.01e-12,
                                         exact = c("n_peak", "n_pairs"))
    } else {
        checks[[file]] <- check_columns(a, b, file)
    }
}
for (name in c("mirror_regions", "direct_mirror")) {
    d <- readRDS(file.path(out, paste0(name, ".rds")))
    expected <- read_parquet(file.path(ref, paste0(name, ".parquet")))
    exact <- c("start", "end", "peak", "center", "focal", "other", "n_pairs", "n_anchor",
               "focal_start", "other_start", "focal_end", "other_end", "score")
    checks[[name]] <- check_columns(d, expected, name, tolerance = 1e-10, relative = 5e-13, exact = exact)
}
write_comparisons(checks, "38m12_mirrors.tsv")
