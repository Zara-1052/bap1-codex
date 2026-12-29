# Rscript verification/core/check_input_integrity.R
# Require every original manifest key, path, comparison basis and expected
# value, including nanoseconds. Compare the historical and present identities
# separately. Record a missing live file even if a frozen copy is available.
source("verification/core/compare.R")
library(data.table)
location <- "verification/core"
strings <- function(file) fread(file, colClasses = "character", sep = "\t", na.strings = c("", "NA"))
now <- strings(file.path(location, "input_identity.tsv"))
then <- strings("../reviews/final/source_integrity.tsv")
contacts <- strings("verification/contacts/33_file_versions.tsv")
files <- strings(file.path(location, "input_files.tsv"))
keys <- c("manifest", "row", "path", "found", "relocated", "basis", "expected")
all_rows <- compare_tables(now[, ..keys], then[, ..keys], "original lookup")
stopifnot(!anyDuplicated(now[, .(manifest,row)]), nrow(now) == nrow(then))
if (sum(all_rows$failed)) { print(all_rows[all_rows$failed > 0, ]); stop("Manifest lookup differs") }
then[, reevaluated := ifelse(expected == observed, "match", "different")]
now[, reevaluated := ifelse(is.na(observed), "missing", ifelse(expected == observed, "match", "different"))]
stopifnot(all(then$reevaluated == then$status), all(now$reevaluated == now$status))
history <- unique(then[basis == "sha256", .(found, size, observed)])
stopifnot(!anyDuplicated(history$found), !anyDuplicated(files$current))
cat("At the review", nrow(history), "files and", sprintf("%.0f", sum(as.numeric(history$size))), "bytes\n")
cat("Current", files[needs_hash == "TRUE", .N], "files and",
    sprintf("%.0f", files[needs_hash == "TRUE", sum(as.numeric(size))]), "bytes\n")
print(then[, .N, by = .(basis, relocated, status)])
print(now[, .N, by = .(basis, relocated, status)])

# The original contact audit and a later independent 33 version inventory
# distinguish the pre-review source from the Dec 19 observation.
delta <- now[, .(manifest, row, path, found, current, basis, expected,
                 review = then$observed, today = observed, review_state = then$status, live_state = status,
                 review_bytes = then$size, live_bytes = size, review_ns = then$mtime_ns, live_ns = mtime_ns)]
delta[, changed_since_review := is.na(today) | today != review]
unchanged <- !delta$changed_since_review
all_rows <- rbind(all_rows, compare_tables(now[unchanged, .(observed, size, mtime_ns, status)],
     then[unchanged, .(observed, size, mtime_ns, status)], "stable sources"))
versions <- delta[changed_since_review == TRUE | review_state != "match"]
print(versions[, .N, by = .(manifest, review_state, live_state)])
if (!all(versions$path %in% contacts$original_path)) {
    print(versions[!path %in% contacts$original_path])
    stop("Unresolved new difference")
}
stopifnot(!anyDuplicated(contacts$original_path))
other <- contacts[match(versions$path, original_path), .(path = original_path, found = live_path,
     current = actual_path, expected = archived_sha256, review = live_sha256, today = current_sha256)]
all_rows <- rbind(all_rows, compare_tables(versions[, names(other), with = FALSE], other,
                                          "three dated contact versions", keys = "path"))
fwrite(versions, file.path(location,"input_version_changes.tsv"), sep = "\t", na = "")
save_comparison(all_rows, file.path(location,"input_lookup.tsv"))
