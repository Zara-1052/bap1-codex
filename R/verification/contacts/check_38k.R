# Rscript verification/contacts/check_38k.R
# Single-precision group means must be reconstructed before comparison.
# Allow 1e-11 absolute for weighted double sums and 1e-10 for t quantiles.
# Require exact denominators and all sign and threshold counts.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
folder <- gene_table_dir
ref <- "../investigations/discordance/results"
keys <- c("gene", "test", "arm", "fold")
actual <- readRDS(file.path(folder, "paired_genes.rds"))
old <- as.data.table(read_parquet(file.path(ref, "paired_genes.parquet")))
checks <- list(check_columns(actual, old, "single-precision paired means", keys, tolerance = 1e-11, exact = "den"))
for (name in c("same_gene_counts.tsv", "same_gene_effects.tsv")) {
    a <- fread(file.path(folder, name))
    b <- fread(file.path(ref, name))
    id <- c("test", "fold", "subset")
    exact <- names(b)
    if (name == "same_gene_effects.tsv") {
        id <- c(id, "arm", "outcome")
        exact <- c("n", "positive", "negative", "higher1", "lower1")
        for (d in list(a, b)) {
            d[, region_supported := genome_lo > 0 | genome_hi < 0]
            d[, pool_supported := pool_lo > 0 | pool_hi < 0]
        }
    }
    checks[[name]] <- check_columns(a, b, name, id, tolerance = 1e-10, relative = 1e-12, exact = exact)
}
write_comparisons(checks, "38k_gene_arms.tsv")
