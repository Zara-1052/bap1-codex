# Rscript verification/contacts/check_66d_all.R
# Reconcile the separately checked chromosome ranges. Verify every
# combination once before summarizing the eight original libraries.
source("verification/contacts/compare.R")
source("66_noncg/pilot_sites.R")
directory <- "verification/contacts"
# The default single-command version writes 66d2_sites.tsv. A grouped
# replay writes disjoint ranges whose union must cover the same coordinates.
complete <- file.path(directory, "66d2_sites.tsv")
parts <- paste0("66d2_sites_", c("chr1_chr10", paste0("group", 1:4)), ".tsv")
if (file.exists(complete)) {
    cells <- fread(complete)
} else {
    cells <- rbindlist(lapply(file.path(directory, parts), fread))
}
stopifnot(nrow(cells) == 19L * 8L * 3L, !anyDuplicated(cells, by = c("chr","track","field")))
qc <- fread("66_noncg/tables/pilot_extract_qc.tsv", colClasses = c(source_mtime = "character"))
idx <- qc[cells, on = .(chr,track), which = TRUE]
stopifnot(!anyNA(idx), all(cells$n == qc$n_obs[idx]), all(cells$different == 0),
          setequal(cells$field, c("p","c","v")), setequal(cells$track,pilot_tracks))
write_precise(cells, file.path(directory, "66d2_every_site.tsv"))
print(cells[, .(n = sum(as.numeric(n)), max = max(maximum), different = sum(different)), by = field])
old <- fread(file.path(directory, "66d_index.tsv"))
stopifnot(nrow(old) == 40L, all(old$source_export == qc[old, on = .(chr,track), n_obs]))
print(old[, .(empty = sum(recovered_pyBigWig == 0), partial = sum(missing > 0 & recovered_pyBigWig > 0),
                lost = sum(missing)), by = track])
cat("Saved complete site verification with all 19 autosomes in 66d2_every_site.tsv\n")
