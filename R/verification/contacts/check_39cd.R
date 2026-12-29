# Rscript verification/contacts/check_39cd.R
# The first draw and every available row ID or sample assignment are exact.
# The 13-digit estimates allow absolute 1e-10 and relative 1e-12 for
# independent ranks and products. Report direct errors to the original
# unrounded estimate and to the older rounded table separately.
source("shared/formats.R")
source("verification/contacts/compare.R")
out <- "39_contact_reviews/tables"
ref <- "../reviews/synthesis_partner_check/results"
primary <- "../investigations/gene_contacts/results"
checks <- list()
keys <- c("population", "assay", "selection", "condition", "target", "split")
new <- fread(file.path(out, "recovered.tsv.gz"))
previous <- fread(file.path(ref, "recovered.tsv.gz"))
measures <- setdiff(names(new), c(keys, "rows", "genes"))
checks$recovered <- check_columns(new, previous, "centered estimates", keys, names(new),
    tolerance = 1e-10, relative = 1e-12, exact = c("rows", "genes"))
for (version in c("archived", "fresh")) {
    folder <- if (version == "archived") primary else "38_gene_contacts/tables"
    prior <- fread(file.path(folder, "estimates.tsv.gz"))
    i <- prior[new, on = keys, which = TRUE]
    stopifnot(!anyNA(i), !anyDuplicated(i), all(prior$triples[i] == new$rows), all(prior$genes[i] == new$genes))
    error <- abs(as.matrix(new[, ..measures]) - as.matrix(prior[i, ..measures]))
    summary <- cbind(new[, ..keys], max_abs = apply(error, 1L, max))
    stopifnot(max(summary$max_abs) < 1e-7)
    write_precise(summary, file.path("verification/contacts", paste0("39c_", version, "_errors.tsv")))
}
for (file in c("support.tsv", "draw_summary.tsv", "draws.tsv.gz", "first_draw.tsv.gz")) {
    x <- fread(file.path(out, file))
    y <- fread(file.path(ref, file))
    if (file == "first_draw.tsv.gz") {
        checks[[file]] <- check_columns(x, y, "first draw and group order")
    } else {
        id <- c("group", "condition", switch(file, support.tsv = NULL, draw_summary.tsv = "metric", "draw"))
        checks[[file]] <- check_columns(x, y, file, id, tolerance = 1e-10, relative = 1e-12,
            exact = c("draws", "n", "n_chr", "focal", "others", "edges", "centers", "positive"))
    }
}
# Every saved index set comes from the regenerated draws. The original
# archive kept only the first draw's IDs, plus all 128 numeric summaries.
t <- as.data.table(read_parquet(file.path(primary, "triples.parquet"),
    c("chrom", "center", "same", "other", "focal", "partner")))
draws <- readRDS(file.path(out, "disjoint_draws.rds"))
available <- readRDS(file.path(out, "disjoint_eligibility.rds"))
scores <- fread(file.path(out, "draws.tsv.gz"))
features <- fread(file.path(out, "draw_summary.tsv"))
for (key in names(draws)) {
    label <- strsplit(key, " ", fixed = TRUE)[[1]]
    eligible <- logical(nrow(t))
    eligible[available[[key]]] <- TRUE
    stopifnot(length(draws[[key]]) == 128L)
    for (i in draws[[key]]) {
        stopifnot(all(eligible[i]), !anyDuplicated(c(t$focal[i], t$partner[i])))
    }
    x <- scores[group == label[1] & condition == label[2]]
    if (!nrow(x)) next
    summary <- features[group == label[1] & condition == label[2]]
    stopifnot(nrow(x) == 128, all(summary$draws == 128))
    for (metric in summary$metric) {
        quantiles <- quantile(x[[metric]], c(.05, .5, .95), names = FALSE)
        select <- which(summary$metric == metric)
        target <- unlist(summary[select, .(p05, median, p95)])
        stopifnot(max(abs(quantiles - target)) < 1e-9)
    }
}
write_comparisons(checks, "39cd_direct_disjoint.tsv")
