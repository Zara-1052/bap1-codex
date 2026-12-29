# Rscript verification/contacts/check_38l4_connected.R
# Run after 38l4 under both sets of input tables. Check every object
# including each omitted-chromosome vector. Use 66b1's edgeR tolerance
# for the one recomputed coefficient only. All ranks must agree exactly.
source("verification/contacts/compare.R")
left <- "verification/contacts/38l4_supplied"
right <- "38_gene_contacts/tables"
a <- readRDS(file.path(right, "ca_inputs.rds"))
b <- readRDS(file.path(left, "ca_inputs.rds"))
stopifnot(identical(names(a), names(b)))
for (field in setdiff(names(a), "predictions")) {
    if (!identical(a[[field]], b[[field]])) stop("Changed ", field)
    cat("Identical", field, "\n")
}
as_predictors <- function(z) {
    data.table(gene_id = z$genes$gene_id, as.data.table(z$predictions),
               rank_edgeR = rank(z$predictions$CA_edger_logFC),
               sign_edgeR = sign(z$predictions$CA_edger_logFC))
}
checks <- list(coefficients = check_columns(as_predictors(a), as_predictors(b),
        "CA predictors", "gene_id", tolerance = 1e-8, relative = 1e-8,
        exact = setdiff(names(as_predictors(a)), "CA_edger_logFC")))
for (name in c("decomposition.tsv", "split_review.tsv", "ca_counts.tsv.gz", "ca_libraries.tsv", "ca.tsv")) {
    checks[[name]] <- check_columns(fread(file.path(right, name)), fread(file.path(left, name)), name)
}
write_comparisons(checks, "38l4_connected.tsv")
