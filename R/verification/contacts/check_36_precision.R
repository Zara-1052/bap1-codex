# Compare retained independent-R passes with the release arithmetic used
# in the final chapter. The production scripts never read these snapshots.
source("verification/contacts/architecture.R")
out <- "verification/contacts"
spec <- list("36d1_native" = c("projections.tsv","measurement_agreement.tsv","masks.tsv"),
             "36g2_first" = c("predict.tsv","predictions.tsv.gz"),
             "36k3_native" = "cross_perturbation.tsv",
             "36j3_native" = c("boundary_effects.tsv","recovered_effects.tsv"))
summary <- cases <- list()
for (folder in names(spec)) for (name in spec[[folder]]) {
    first <- fread(file.path(out, folder, name))
    final <- fread(file.path(tables36, name))
    stopifnot(nrow(first) == nrow(final))
    labels <- names(first)[vapply(first, is.character, TRUE)]
    for (field in labels) stopifnot(identical(first[[field]], final[[field]]))
    fields <- intersect(c("estimate","rho","spearman","Q2","increment"), names(first))
    if (name == "predictions.tsv.gz") fields <- grep("tree", names(first), value = TRUE)
    for (field in fields) {
        a <- first[[field]]
        b <- final[[field]]
        changed <- which(abs(a-b) > 2e-9)
        stopifnot(all(is.na(a) == is.na(b)))
        interval <- function(data) data$lo > 0 | data$hi < 0
        changed_interval <- if (field == "estimate") sum(interval(first) != interval(final)) else NA_integer_
        k <- paste(name, field)
        summary[[k]] <- data.table(pass = folder, name, field, n = sum(is.finite(a)),
                             changed = length(changed), max_abs = max(abs(a - b), na.rm = TRUE),
                             signs = sum(sign(a) != sign(b), na.rm = TRUE), changed_interval)
        if (!length(changed)) next
        id <- if ("idx" %in% names(first)) first$idx[changed] else apply(first[changed, ..labels], 1, paste, collapse = "|")
        cases[[k]] <- data.table(name, field, row = changed, id = as.character(id), previous = a[changed],
                                 current = b[changed], delta = b[changed] - a[changed])
    }
}
results <- rbindlist(summary)
write_precise(results, file.path(out, "36_precision.tsv"))
write_precise(rbindlist(cases), file.path(out, "36_precision_rows.tsv.gz"))
print(results[changed > 0 | signs > 0])
cat("Saved numerical sensitivity comparisons in", out, "\n")
