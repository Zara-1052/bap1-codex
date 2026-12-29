# Rscript verification/contacts/check_38l3.R
# Exact partner identities and distances. Allow 1e-10 absolute plus
# 5.01e-12 relative for the printed rank estimates and Student intervals.
source("verification/contacts/compare.R")
out <- "38_gene_contacts/tables"
prior <- "../reviews/synthesis_gene_check/results"
checks <- list()
tables <- list(association = c("test", "subset", "metric", "comparison"),
    neighbor_pairs = c("chrom", "test", "subset", "left_id", "right_id"),
    neighbor_ranks = c("test", "subset", "metric", "comparison", "measure"),
    development = c("test", "metric", "where", "stage"))
for (name in names(tables)) {
    file <- paste0(name, ".tsv")
    a <- fread(file.path(out, file))
    b <- fread(file.path(prior, file))
    stopifnot(setequal(names(a), names(b)))
    checks[[name]] <- check_columns(a, b, name, tables[[name]], tolerance = 1e-10, relative = 5.01e-12,
        exact = c("n_genes", "n_pairs", "n", "mid_dist", "median_kb"))
}
write_comparisons(checks, "38l3_gene_neighbors.tsv")
