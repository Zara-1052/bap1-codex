# Rscript verification/contacts/check_33a_refresh.R
# Compare every field after improving the 12 peak-mean inputs. Permit
# differences only in the peak means. Every other column must be identical.
source("verification/contacts/compare.R")
backup <- "verification/contacts/mean_precision"
files <- c("33_compartments/tables/pc1_bins.rds", "34_regional/tables/multi25.rds", "34_regional/tables/axis25.rds")
checks <- lapply(files, function(file) {
    before <- readRDS(file.path(backup, basename(file)))
    after <- readRDS(file)
    stopifnot(identical(names(before), names(after)), nrow(before) == nrow(after))
    fields <- grep("^(adult|P12)_H(2AK119ub|3K27me3|3K27ac)_(fold|ctrl)$", names(before), value = TRUE)
    other <- setdiff(names(before), fields)
    bad <- other[!vapply(other, function(k) identical(before[[k]], after[[k]]), TRUE)]
    if (length(bad)) { print(bad); stop("Unexpected change in ", file) }
    tested <- check_columns(after, before, basename(file), fields = fields, tolerance = 1e-13)
    cat(file, length(other), "other fields bitwise identical\n")
    tested
})
manifest <- readLines(file.path(backup, "before.sha256"))
paths <- substring(manifest, 67L)
comparison <- data.table(path = paths, before = substr(manifest, 1L, 64L),
        after = vapply(paths, function(path) digest::digest(file = path, algo = "sha256"), ""))
comparison[, identical := before == after]
print(comparison[identical == FALSE, path])
write_precise(comparison, file.path(backup, "connected.tsv"))
write_comparisons(checks, "mean_precision/changes.tsv")
