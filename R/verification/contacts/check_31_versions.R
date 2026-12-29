# Rscript verification/contacts/check_31_versions.R
# Distinguish the Dec 19 archive, the two Dec 20 source lists and the
# present shared files. Never refresh or overwrite an archived copy.
source("verification/contacts/compare.R")
library(digest)
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
runs <- file.path(lab, "workdir/overlap/runs")
paper <- file.path(lab, "hic/cool/paper")
prior <- "../reviews/paper_versions"
synth <- "../reviews/synthesis_contacts"
out <- "verification/contacts"
hash_file <- function(path) {
    if (!file.exists(path) || dir.exists(path)) return("absent")
    digest(file = path, algo = "sha256")
}
hash_copy <- function(path, source, expected) {
    raw_digest <- hash_file(path)
    if (raw_digest == expected || !endsWith(path, ".gz") || raw_digest == "absent") return(raw_digest)
    # The archive compressed some originally uncompressed BED and TSV files.
    con <- gzfile(path, "rb")
    on.exit(close(con))
    digest(readBin(con, "raw", 100000000L), algo = "sha256", serialize = FALSE)
}
moved <- function(path) {
    path <- gsub("diffhic/diffhic_troubleshoot/", "edger_differential/loops_edger/", path, fixed = TRUE)
    path <- gsub("diffhic_troubleshoot/", "edger_differential/loops_edger/", path, fixed = TRUE)
    path <- gsub("diffhic_3x3_loops_", "edger_3x3_loops_", path, fixed = TRUE)
    gsub("cool/megaenhancer_report/", "cool/exploratory/megaenhancer_report/", path, fixed = TRUE)
}
# Identify the old observations and verify every available reference copy.
snap <- fread("../paper/sources/manifest.tsv", na.strings = c("", "NA"))
snapshot <- snap[, .(phase = "Dec19", path = file.path(lab, source_relative_to_lab_root),
                     sha256, saved_copy = fifelse(is.na(copy), NA_character_, file.path("../paper/sources", copy)))]
parts <- list(snapshot)
for (name in c("lab_sources.tsv", "loop_sources.tsv")) {
    d <- fread(file.path(synth, "checks", name), na.strings = c("", "NA"))
    parts[[name]] <- d[, .(phase = name, path, sha256,
        saved_copy = fifelse(is.na(copy), NA_character_, file.path(synth, "data/lab", copy)))]
}
late <- fread("../synthesis/hic/sources.tsv")
parts[["2E"]] <- late[, .(phase = "Dec20_2E", path = source, sha256, saved_copy = file.path("../synthesis/hic", file))]
catalogue <- rbindlist(parts)
catalogue[, current_path := moved(path)]
catalogue[, current := vapply(current_path, hash_file, character(1))]
catalogue[, status := fcase(current == sha256, "identical", current == "absent", "absent", default = "changed")]
catalogue[!is.na(saved_copy), frozen := mapply(hash_copy, saved_copy, path, sha256, USE.NAMES = FALSE)]
print(catalogue[, .N, by = .(phase, status)])
print(catalogue[!is.na(frozen) & frozen != sha256, .(path, saved_copy)])
fwrite(catalogue, file.path(out, "31_current_versions.tsv"), sep = "\t", na = "NA")
# The Dec 20 closure was a comparison of two dated inventories. Rebuild
# their union rather than labelling today's hashes as historical observations.
first <- fread("../synthesis/data/hic_identity.tsv")
stopifnot(all(first$same == (first$paper_digest == first$live_digest)))
initial <- catalogue[phase %in% c("lab_sources.tsv", "loop_sources.tsv")]
stopifnot(nrow(initial) == nrow(first), all(initial$path == first$file),
          all(initial$sha256 == first$paper_digest))
updates <- unique(rbind(first[, .(source = file, previous = live_digest)], late[, .(source, previous = sha256)]))
stopifnot(!anyDuplicated(updates$source))
previous <- fread("../synthesis/data/paper_last_check.tsv")
stopifnot(all(previous$matches == (previous$previous == previous$observed)))
checks <- list(check_columns(updates, previous, "dated source union", "source", "previous"))
updates[, observed := vapply(source, hash_file, character(1))]
updates[, matches := previous == observed]
fwrite(updates, file.path(out, "31_recheck_94.tsv"), sep = "\t")
print(updates[, .N, by = matches])

# Match candidate combined run tables by query and target before comparing
# counts, effect, z and corrected P. July/November removed runs are named.
cells <- fread("31_panels/tables/svg_cells.tsv")
files <- list.files(runs, recursive = TRUE, full.names = TRUE, pattern = "combined.*[.]csv$")
screen <- list()
for (file in files) {
    d <- fread(file)
    if (!all(c("QuerySet", "TargetSet") %in% names(d))) next
    for (id in c("1C", "2E")) {
        x <- cells[panel == id]
        stopifnot(!anyDuplicated(x, by = c("query", "target")))
        idx <- x[d, on = .(query = QuerySet, target = TargetSet), which = TRUE]
        take <- which(!is.na(idx))
        if (!length(take)) next
        same <- function(column) {
            if (!column %in% names(d)) return(rep(FALSE, length(take)))
            a <- as.numeric(d[[column]][take])
            b <- as.numeric(x[[column]][idx[take]])
            !is.na(a) & !is.na(b) & abs(a - b) <= pmax(1e-13, 1e-12 * pmax(abs(a), abs(b)))
        }
        count <- same("observed")
        effect <- same("log2OR")
        z_p <- same("z") & same("padj")
        all_values <- count & effect & z_p & same("n_query")
        if (id == "1C") all_values <- all_values & same("log2FE")
        screen[[paste(file, id)]] <- data.table(panel = id, file = substring(file, nchar(runs) + 2L),
            total_rows = nrow(d), same_pair = length(take), same_observed = sum(count), same_logOR = sum(effect),
            same_z_padj = sum(z_p), all_numeric_fields = sum(all_values))
    }
}
historical <- fread(file.path(prior, "candidate_runs.tsv"))
now <- rbindlist(screen)
keys <- c("panel", "file")
comparison <- merge(historical, now, by = keys, all = TRUE, suffixes = c("_original", "_new"))
comparison[, state := fcase(is.na(total_rows_original), "new", is.na(total_rows_new), "absent", default = "retained")]
fwrite(comparison, file.path(out, "31_candidate_runs.tsv"), sep = "\t", na = "NA")
print(comparison[, .N, by = state])
retained <- comparison[state == "retained", ..keys]
checks[[2]] <- check_columns(now[retained, on = keys], historical[retained, on = keys], "shared candidate runs", keys)
# Recompute present duplicate-file relationships by hash. Only source
# identities are recorded, never the text of a private lab notebook.
former <- fread(file.path(prior, "copies.tsv"))
lookups <- list.files(file.path(lab, "workdir/overlap"), recursive = TRUE, full.names = TRUE)
paths <- file.path(paper, former$file)
twins <- rbindlist(lapply(paths, function(path) {
    checksum <- hash_file(path)
    choices <- if (endsWith(path, ".csv")) files else lookups[basename(lookups) == basename(path)]
    candidates <- choices[vapply(choices, hash_file, character(1)) == checksum]
    data.table(file = substring(path, nchar(paper) + 2L), new_digest = checksum,
        current_copies = paste(substring(candidates, nchar(file.path(lab, "workdir/overlap")) + 2L), collapse = "|"))
}))
fwrite(merge(former, twins, by = "file"), file.path(out, "31_current_copies.tsv"), sep = "\t")
write_comparisons(checks, "31_version_checks.tsv")
stopifnot(!any(catalogue$frozen != catalogue$sha256, na.rm = TRUE))
