# Rscript verification/contacts/check_66f1.R
# Gene and minimum site counts exact. Refit log fold and FDR fields use
# the existing 66b1 tolerance, all other fields use source printing
# precision plus 1e-12 absolute error for means. Correlations and slopes
# based on a recomputed QL coefficient may inherit its numerical allowance.
source("verification/contacts/compare.R")
out <- "66_noncg/tables"
prior <- "../investigations/noncg/results"
g <- fread(file.path(out,"pilot_genes.tsv.gz"))
old <- fread(file.path(prior,"pilot_genes.tsv.gz"))
cols <- grep("edger", names(old), value = TRUE)
tests <- list(
  check_columns(g,old,"all measured pilot genes", keys = "gene_id", fields = setdiff(names(old),cols),
            tolerance = 1e-12, relative = 5e-10, exact = names(old)[vapply(old, is.integer, TRUE)]),
  check_columns(g,old,"connected QL fields","gene_id", fields = cols, tolerance = 1e-8, relative = 1e-8))
x <- fread(file.path(out,"pilot_gene_correlations.tsv"))
y <- fread(file.path(prior,"pilot_gene_correlations.tsv"))
for (derived in c(TRUE,FALSE)) {
    tag <- if (derived) "QL-based comparisons" else "direct chemistry comparisons"
    filter <- function(d) d[grepl("edger",selection) == derived]
    tests[[tag]] <- check_columns(filter(x), filter(y), tag, c("context","method","subset","selection"),
               tolerance = if (derived) 1e-8 else 1e-12, relative = 5e-10,
               exact = c("n","n_available","median_min_n"))
}
write_comparisons(tests,"66f1.tsv")
