source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_protocol/tables"
study <- "../investigations/polycomb"
logs <- file.path(study, "logs")
archive <- file.path(reference, "records")
source("29_protocol/command_words.R")
fresh <- function(name) read_history(file.path(out, paste0(name, ".tsv")))
prior <- function(name) read_history(file.path(archive, paste0(name, ".tsv")))
normalize_flags <- function(d, cols) {
  for (x in cols) d[, (x) := toupper(get(x))]
  d
}

# 1. Check every byte-level digest in each inventory. Surface all
# additions before comparing the historical population on its own.
new_sync <- fresh("sync")
new_retained <- fresh("retained")
saved_sync <- prior("sync")
additional <- new_sync[!saved_sync, on = "path"]
print(additional)
stopifnot(nrow(additional) == 1L, additional$path == ".DS_Store")
fwrite(additional, "verification/chromatin/fields/29pr01_extra_file.tsv", sep = "\t")
compare_tables("29pr01_sync", new_sync[!additional, on = "path"], saved_sync, "path")
compare_tables("29pr01_retained", new_retained, prior("retained"), "path")
compare_tables("29pr01_retained_before", new_retained, prior("before_zic_path_retained"), "path")
before <- prior("before_zic_path_sync")
movement <- merge(before, saved_sync, by = "path", all = TRUE, suffixes = c("_before", "_after"))
movement <- movement[is.na(sha256_before) | is.na(sha256_after) | sha256_before != sha256_after]
movement[, change := fcase(is.na(sha256_before), "added", is.na(sha256_after), "removed", default = "changed")]
print(movement[, .(path, change)])
stopifnot(nrow(movement) == 12L, sum(movement$change == "added") == 4L,
          sum(movement$change == "changed") == 8L)
old_version <- movement[path == "code/zic_locus.py", sha256_before]
stopifnot(identical(old_version, new_sync[path == "earlier/zic_paths/zic_locus.py", sha256]))
for (name in c("zic_lab_loops.tsv", "zic_minto_loops.tsv")) {
  files <- new_sync[path %in% c(file.path("earlier/zic_paths", name), file.path("results", name))]
  stopifnot(nrow(files) == 2L, uniqueN(files$sha256) == 1L,
            identical(files$sha256[1], before[path == file.path("results", name), sha256]))
}
fwrite(movement, "verification/chromatin/fields/29pr01_changes.tsv", sep = "\t")
for (tab in list(new_retained, saved_sync))
  cat(tab$tree[1], nrow(tab), "files,", sum(as.numeric(tab$nbytes)), "bytes verified\n")

# 2. Preserve literal quoted command arguments. The archived empty
# strings for missing exit codes and timestamps represent missing data.
current <- fresh("executions")
before <- prior("executions")
stopifnot(identical(current$label, before$label))
compare_tables("29pr02_commands", current, before, "label")
entries <- fresh("entry_scripts")
earlier <- normalize_flags(prior("entry_scripts"), "agrees_with_current")
compare_tables("29pr02_entries", entries, earlier, c("label", "program"))
stopifnot(identical(entries$label, earlier$label), identical(entries$program, earlier$program))
excluded <- fresh("other_logs")
stopifnot(setequal(excluded$file, c("conway_compare_pilot.log", "takei_data_check.log", "takei_open_data.log")))
extra <- fresh("adjacent_hashes")
for (i in seq_len(nrow(extra))) {
  path <- file.path(logs, paste0(extra$label[i], ".log"))
  stopifnot(any(startsWith(readLines(path), extra$sha[i])))
}
cat(nrow(extra), "adjacent fragment hashes outside the source headers\n")

# 3. First use only code and earlier, then verify the additional hashes
# against an independent inventory of the entire original research tree.
for (kind in c("source_revisions", "source_revisions_unavailable")) {
  expected <- normalize_flags(prior(kind), "current")
  compare_tables(paste0("29pr03_", kind), fresh(kind), expected, c("program", "sha", "state"))
}
compare_tables("29pr03_core", fresh("common_sources"), normalize_flags(prior("common_sources"), "agrees"),
               c("name", "observed_sha"))
all_sources <- fread("verification/reference_files.tsv", select = c("source", "sha256"))
miss <- fresh("expanded/still_missing")
found <- fresh("expanded/recovered")
for (i in seq_len(nrow(found))) {
  p <- file.path("investigations/polycomb", found$available[i])
  stopifnot(identical(all_sources[source == p, sha256], found$sha[i]))
}
stopifnot(!any(miss$sha %in% all_sources$sha256))
observed <- fresh("expanded/launch_versions")
stopifnot(all(is.na(observed$path) == !(observed$sha %in% all_sources$sha256)))
cat(nrow(found), "recovered direct revisions and", nrow(miss), "remaining without known copy\n")
cat(sum(is.na(observed$path)), "distinct launch program versions unavailable, including indirect entries\n")
