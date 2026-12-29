# Rscript verification/contacts/rejoin_37k.R
# Isolate a translation error before the independent complete rerun.
# The first 37k1 translation used the coding-only annotation to compute
# TSS metadata. The original used all gene types. Reattach the new TSS
# fields to the unchanged freshly measured region means, following all
# coordinates and original row indices before passing them downstream.
library(data.table)
source("shared/precision.R")
out <- "37_nuclear/tables"
corrected <- readRDS(file.path(out, "lab_windows.rds"))
first <- readRDS(file.path(out, "site_values.rds"))
stopifnot(!anyDuplicated(first, by = c("panel", "source_index")))
for (key in setdiff(names(corrected), c("tss_inside", "tss_dist"))) {
    stopifnot(all(corrected[[key]] == first[[key]]))
}
d <- first[, .(panel, source_index, chrom, start, end, coding_distance = tss_dist, coding_inside = tss_inside)]
d[, c("all_distance", "all_inside") := .(corrected$tss_dist, corrected$tss_inside)]
print(d[, .(n = .N, changed_distance = sum(coding_distance != all_distance),
            changed_overlap = sum(coding_inside != all_inside)), by = panel])
write_precise(d, "verification/contacts/37k1_annotation_correction.tsv")
stopifnot(all(d$all_distance <= d$coding_distance), all(d$all_inside >= d$coding_inside))
attached <- cbind(corrected, first[, setdiff(names(first), names(corrected)), with = FALSE])
stopifnot(identical(names(attached), names(first)))
saveRDS(attached, file.path(out, "site_values.rds"))
write_precise(attached, file.path(out, "site_values.tsv.gz"))
cat("Only tss_dist and tss_inside changed. Retained all independent 37k2 measurements\n")
