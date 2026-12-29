# Rscript verification/contacts/check_38r.R
# Independent derivations must retain exact assignments, counts, library
# and model identities. The original review required 1e-13 on weights and
# 2e-8 on statistical fields. Check the printed review itself more tightly
# at 1e-10 absolute + 1e-12 relative for its 13-digit estimates.
source("38_gene_contacts/sites.R")
source("verification/contacts/compare.R")
out <- "38_gene_contacts/scale_review"
review <- "../reviews/synthesis_scale_check"
prior <- "../investigations/gene_contacts/results"
checks <- list()
keys <- c("scope", "reference", "scale", "statistic", "bins", "genes", "mark")
tables <- list(effects = c(keys, "stage"), pools = c(keys, "sample_id"), ranges = c(keys, "stage"),
    top_genes = "gene", top_summary = "group", mixture_arms = c("reference", "scale", "tail", "category"),
    mixture_limits = "reference", within_range = c("reference", "offset"),
    chromosome = c("reference", "offset", "omitted"))
for (name in names(tables)) {
    file <- paste0(name, ".tsv")
    a <- fread(file.path(out, file))
    b <- fread(file.path(review, file))
    stopifnot(setequal(names(a), names(b)))
    checks[[name]] <- check_columns(a, b, name, tables[[name]], tolerance = 1e-10, relative = 1e-12,
        exact = c("bins", "genes", "tail_bins", "bins_per_tail", "positive", "negative", "both_pos", "both_neg"))
}
sources <- fread(file.path(review, "inputs.tsv"))
sources[, current := vapply(file.path("..", file), digest::digest, "", file = TRUE, algo = "sha256")]
stopifnot(all(sources$current == sources$sha256))
fwrite(sources, "verification/contacts/38r_inputs.tsv", sep = "\t")
# Recompute the original review-vs-primary diagnostics against both the
# supplied reference tables and fresh R results. Floating-point maxima
# need not be byte-identical for independent numerical implementations.
spec <- fread(file.path(review, "agreement.tsv"))
agree <- list()
for (label in c("weights", "levels", "changes", "bounds")) {
    name <- switch(label, weights = "weights.rds", levels = "libraries.tsv.gz",
        changes = "effects.tsv", bounds = "ranges.tsv")
    original <- switch(label, levels = "scale_libraries.tsv.gz", changes = "scale_change.tsv", bounds = "scale_bounds.tsv")
    d <- if (label == "weights") readRDS(file.path(out, name)) else fread(file.path(out, name))
    columns <- spec[table == label, measure]
    match_keys <- switch(label, weights = c("chrom", "start", "gene", "reference"),
                      levels = c(keys, "sample_id"), c(keys, "stage"))
    for (version in c("archived", "fresh")) {
        folder <- if (version == "archived") prior else gene_table_dir
        if (label == "weights") {
            expected <- if (version == "archived") as.data.table(read_parquet(file.path(folder, "scale_weights.parquet"))) else
                readRDS(file.path(folder, "scale_weights.rds"))
            d[, within_label := sign(within)]
            d[, between_label := sign(between)]
            expected[, within_label := sign(within)]
            expected[, between_label := sign(between)]
        } else {
            expected <- fread(file.path(folder, original))
        }
        expected <- expected[reference %in% c("ac20", "P21ratio", "P21_input", "P21_IP")]
        fields <- if (label == "weights") c(columns, "within_label", "between_label") else columns
        id <- paste(version, label)
        checked <- check_columns(d, expected, id, match_keys, fields, exact = c("within_label", "between_label"),
                                tolerance = if (label == "weights") 1e-13 else 2e-8)
        checks[[id]] <- checked
        agree[[id]] <- checked[field %in% columns, .(version = version, table = label, measure = field,
            values = n - missing, max_absolute_error = max_abs)]
    }
}
comparison <- rbindlist(agree)
checks$coverage <- check_columns(comparison[version == "archived"], spec,
    "review coverage", c("table", "measure"), fields = "values")
comparison <- merge(comparison, spec[, .(table, measure, prior_max = max_absolute_error)], by = c("table", "measure"))
write_precise(comparison, "verification/contacts/38r_crosscheck.tsv")
write_comparisons(checks, "38r_review.tsv")
