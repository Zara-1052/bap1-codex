# Rscript verification/contacts/check_38p345.R
# Require exact covariate names and order, chromosome labels, support,
# missingness, bin identities and interval decisions. Allow discrepancies
# up to 1e-8 points on residuals, 1e-9 in weighted statistics, and 1e-11
# relative for products and the 13-digit serialized scores. The normal
# equations have an explicit ridge penalty of .02 times training mass.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- gene_table_dir
prior <- "../investigations/gene_contacts/results"
checks <- list()
grid <- as.data.table(read_parquet(file.path(prior, "grid.parquet"), c("chrom", "start", "gene")))
t <- as.data.table(read_parquet(file.path(prior, "triples.parquet"),
    c("chrom", "center", "same", "other", "focal", "partner")))
lookup <- lapply(c("center", "same", "other"), function(arm) {
    query <- data.table(chrom = t$chrom, start = t[[arm]] * 5000L)
    grid[query, on = .(chrom, start), which = TRUE]
})
stopifnot(!anyNA(unlist(lookup)))
mask <- readRDS(file.path(out, "repeat_choices/grid.rds"))$masks
for (id in c("all", "female", "male", "external")) {
    output <- if (id == "external") "reference" else paste0("models_", id)
    model <- if (id == "external") "reference_model" else output
    outcome <- if (id == "external") "outcome" else "target"
    a <- fread(file.path(out, paste0(model, ".tsv")))
    b <- fread(file.path(prior, paste0(model, ".tsv")))
    checks[[model]] <- check_columns(a, b, model, c("model", outcome),
        tolerance = 1e-9, relative = 1e-11, exact = "bins")
    source <- if (id == "external") "reference_residuals" else paste0("adjusted_", id)
    original <- as.data.table(read_parquet(file.path(prior, paste0(source, ".parquet"))))
    current <- readRDS(file.path(out, paste0(source, ".rds")))
    checks[[source]] <- check_columns(current, original, source, tolerance = 1e-8,
        relative = 1e-11, exact = c("start", "gene"))
    support <- readRDS(file.path(out, "adjustments", paste0(id, "_models.rds")))
    predicted <- is.finite(original$raw_T1)
    stopifnot(identical(predicted, support$measured))
    available <- Reduce("&", lapply(lookup, function(i) predicted[i]))
    for (key in names(support$choices)) {
        stopifnot(identical(available & mask[[key]], support$choices[[key]]))
    }
    effects <- if (id == "external") "reference_comparisons" else paste0("residuals_", id)
    x <- fread(file.path(out, paste0(effects, ".tsv")))
    y <- fread(file.path(prior, paste0(effects, ".tsv")))
    for (d in list(x, y)) d[, excludes_zero := lo > 0 | hi < 0]
    checks[[effects]] <- check_columns(x, y, effects, c("model", "group", "target", "stat"),
        tolerance = 1e-9, relative = 1e-11, exact = c("rows", "genes", "chromosomes"))
    cat("Checked", id, sum(predicted), "distinct bins and", sum(available), "triplets\n")
}
for (name in c("expression_groups", "expression_amplitude")) {
    x <- fread(file.path(out, paste0(name, ".tsv")))
    y <- fread(file.path(prior, paste0(name, ".tsv")))
    keys <- if (name == "expression_groups") c("selection", "group", "target", "stat") else
        c("source", "group", "direction", "outcome", "which")
    for (d in list(x, y)) d[, excludes_zero := lo > 0 | hi < 0]
    checks[[name]] <- check_columns(x, y, name, keys, tolerance = 1e-9, relative = 1e-11,
        exact = c("rows", "genes", "chromosomes"))
}
members <- readRDS(file.path(out, "expression_subsets.rds"))
normal <- as.data.table(read_parquet(file.path(prior, "external.parquet")))
available <- complete.cases(normal[, .(P7_gc, P14_gc, adult_gc, P7_other, P14_other, adult_other)])
ok <- Reduce("&", lapply(lookup, function(i) available[i]))
for (id in names(members)) {
    parts <- strsplit(id, " ", fixed = TRUE)[[1]]
    score <- sub("_(near|apart)$", "", parts[1])
    x <- normal[[score]]
    difference <- abs(x[lookup[[1]]] - x[lookup[[3]]])
    selected <- if (endsWith(parts[1], "_near")) difference <= 1 else difference >= 2
    expected <- which(ok & selected & mask[[parts[2]]])
    stopifnot(identical(members[[id]], expected))
}
write_comparisons(checks, "38p345_adjustments.tsv")
