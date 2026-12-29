# Rscript verification/contacts/check_38l12.R
# Exact keys, denominators, minima and sign counts. Direct means multiply
# weights before summing, with double precision. Allow absolute 1e-10 or
# 5.01e-12 relative for 12-significant-digit summaries and t quantiles.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
ref <- "../reviews/synthesis_gene_check/results"
out <- gene_table_dir
checks <- list()
a <- readRDS(file.path(out, "direct_regions.rds"))
b <- read_parquet(file.path(ref, "direct_regions.parquet"))
stopifnot(setequal(names(a), names(b)))
keys <- c("gene", "chrom", "test", "fold", "arm")
checks$regions <- check_columns(a, b, "integer arm means", keys, tolerance = 1e-10, relative = 5e-13,
                               exact = c("sites", "min_typed", "min_reads"))
tables <- list(support = "chrom", count_check = "chrom",
    site_checks = c("test", "fold", "metric"), geography = c("test", "fold", "subset", "arm", "metric"),
    same_gene_share = c("test", "fold", "subset"), recurrence = c("test", "subset", "order", "assess"))
for (name in names(tables)) {
    file <- paste0(name, ".tsv")
    a <- fread(file.path(out, file))
    b <- fread(file.path(ref, file))
    stopifnot(setequal(names(a), names(b)))
    exact <- c("arms", "compared", "n", "positive", "negative")
    if (name %in% c("support", "count_check", "same_gene_share")) exact <- names(b)
    if (name == "recurrence") exact <- setdiff(names(b), "product_marginal")
    if (name == "geography") for (d in list(a, b)) {
        d[, pool := pool_lo > 0 | pool_hi < 0]
        d[, genome := ge_lo > 0 | ge_hi < 0]
    }
    checks[[name]] <- check_columns(a, b, name, tables[[name]], tolerance = 1e-10,
                                    relative = 5.01e-12, exact = exact)
}
write_comparisons(checks, "38l12_gene_review.tsv")
