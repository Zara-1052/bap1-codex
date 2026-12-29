# Rscript verification/contacts/check_33_versions.R
# Check two versions of the input manifest and their relocation rules.
# Original review rehashed 49 small or selected Hi-C records plus two
# figure checks. Larger unchanged files had only size evidence there.
source("verification/contacts/compare.R")
root <- "../reviews/audit_contacts"
archive <- file.path(root, "archive")
live <- file.path(root, "live")
old <- "../investigations/contacts/results"
lab <- Sys.getenv("LAB_RS", "/data2/rs_256")
hash <- function(name) if (file.exists(name)) digest::digest(file = name, algo = "sha256") else NA_character_
stopifnot(hash(file.path(archive, "input_index.tsv")) == hash(file.path(old, "input_index.tsv")),
          hash(file.path(archive, "panel_inputs.tsv")) == hash("../investigations/nuclear/results/panel_inputs.tsv"))
index <- fread(file.path(archive, "input_index.tsv"), integer64 = "double")
panel <- fread(file.path(archive, "panel_inputs.tsv"))
stopifnot(nrow(index) == 249L)
selected <- rbindlist(list(index, panel), fill = TRUE)[startsWith(path, "/data2/rs_256/hic/")]
selected[, moved := sub("/cool/diffhic_troubleshoot/", "/cool/diffhic/diffhic_troubleshoot/", path)]
selected[, moved := sub("/cool/megaenhancer_report/", "/cool/exploratory/megaenhancer_report/", moved)]
# A further relocation after the review renamed the old edgeR directory,
# the two exported loop TSVs and several programs.
current_path <- function(previous) {
    p <- sub("/cool/diffhic/diffhic_troubleshoot/", "/cool/edger_differential/loops_edger/", previous)
    p <- sub("diffhic_3x3_loops_", "edger_3x3_loops_", p)
    sub("^/data2/rs_256", lab, p)
}
selected[, actual_path := current_path(moved)]
selected[, check_hash := bytes < 120000000 | endsWith(path, ".bed") |
              grepl("Figure4_plot.ipynb$|stage_fig4_data.py$|README.md$|/F4G_", path)]
absent <- selected[!file.exists(actual_path)]
if (nrow(absent)) print(absent[, .(path, sha256)])
stopifnot(!anyNA(selected$check_hash), all(basename(absent$path) == "STALLED_SILENCING_ANALYSIS.md"))
size_only <- selected[check_hash == FALSE]
size_only[, now_bytes := file.size(actual_path)]
write_precise(size_only, "verification/contacts/33_size_only.tsv")
stopifnot(all(size_only$bytes == size_only$now_bytes))
nominal <- selected[check_hash == TRUE, .(original_path = path, live_path = moved, archived_sha256 = sha256)]
added <- file.path("/data2/rs_256/hic/cool/paper", c("Figure4_development/figures/F4G_k27me3_pc1_by_cko_direction.png",
                                                  "Figure2_active_cis_loops/README.md"))
nominal <- rbind(nominal, data.table(original_path = added, live_path = added, archived_sha256 = ""))
frozen <- fread(file.path(live, "verified.tsv"))
entries <- check_columns(nominal, frozen, "review inventory", "original_path", names(nominal))
frozen[, actual_path := current_path(live_path)]
frozen[, current_sha256 := vapply(actual_path, hash, "")]
frozen[, snapshot_sha256 := vapply(copy, function(name) if (nzchar(name)) hash(file.path(live, name)) else "", "")]
# snapshot.py assigned both study and figure READMEs the same target
# filename. The later copy survived. Restore the earlier exact bytes from
# the current laboratory copy only if both recorded hashes agree.
frozen[, corrected_copy := copy]
frozen[, corrected_sha256 := snapshot_sha256]
collision <- which(nzchar(frozen$copy) & duplicated(frozen$copy, fromLast = TRUE))
stopifnot(length(collision) == 1L, frozen$copy[collision] == "README.md.txt",
          frozen$current_sha256[collision] == frozen$archived_sha256[collision],
          frozen$current_sha256[collision] == frozen$live_sha256[collision])
recovered <- "verification/contacts/33_fixed_locus_README.md.txt"
if (!file.exists(recovered)) stopifnot(file.copy(frozen$actual_path[collision], recovered))
frozen[collision, `:=`(corrected_copy = recovered, corrected_sha256 = hash(recovered))]
frozen[, same_at_review := live_sha256 == archived_sha256]
frozen[, same_today := live_sha256 == current_sha256]
frozen[, relocated := original_path != live_path]
print(frozen[, .N, by = .(relocated, same_at_review, same_today)])
print(frozen[same_today == FALSE, .(original_path, live_sha256, current_sha256)])
write_precise(frozen, "verification/contacts/33_file_versions.tsv")
stopifnot(nrow(frozen) == 51L, nrow(frozen[relocated == TRUE]) == 12L,
          all(frozen[relocated == TRUE, same_at_review]),
          all(frozen[nzchar(copy), corrected_sha256 == live_sha256]))
# Preserve the effect of restaging separately from its timestamps.
versions <- rbindlist(lapply(c("direction_files.tsv", "direction_validation_files.tsv", "prior_files.tsv",
                              "legacy_marks_files.tsv"), function(name) {
    s <- fread(file.path(old, name), integer64 = "double")
    s[, manifest := name]
    s[, current_sha256 := vapply(path, hash, "")]
    s[, source_copy := vapply(file.path(dirname(old), "source", basename(path)), hash, "")]
    s[, matches := sha256 == current_sha256]
    s
}))
write_precise(versions, "verification/contacts/33_panel_inputs.tsv")
print(versions[, .N, by = .(manifest, matches)])
stopifnot(all(versions[!is.na(source_copy), source_copy == sha256]),
          all(versions[manifest != "direction_files.tsv", matches]),
          all(versions[!grepl("Figure4_development/", path), matches]))
write_comparisons(list(entries), "33_version_manifest.tsv")
