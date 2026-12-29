# Rscript verification/contacts/check_32n.R
# The ridge models differ in centering, clipping and assembly of crossproducts.
# Numerical tolerance is 1e-9 + 5e-10 relative for the archived decimal files.
source("verification/contacts/compare.R")
out <- "32_promoters/tables"
prior <- "../investigations/contacts/results"
keys <- list(split_gain = c("phase","model1","model2"), split_model = c("phase","model"),
             adjust_models = c("selection","outcome","model"), adjust_gains = c("selection","outcome","model1","model2"),
             adjust_residual = c("selection","model"))
checks <- list()
for (name in names(keys)) {
    file <- paste0("orientation_", name, ".tsv")
    x <- fread(file.path(out, file))
    y <- fread(file.path(prior, file))
    if ("delta_q2" %in% names(x)) {
        for (d in list(x, y)) d[, c("direction","lo","hi") := .(sign(delta_q2), sign(p025), sign(p975))]
    }
    checks[[file]] <- check_columns(x, y, file, keys = keys[[name]], tolerance = 1e-9, relative = 5e-10,
                   exact = c("genes","n","n_genes","n_chrom","chrom_better","chrom_total"))
}
write_comparisons(checks, "32n.tsv")
