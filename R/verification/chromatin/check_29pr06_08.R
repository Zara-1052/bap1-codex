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

# Check nested calls against the grouping logs independently of their
# own headers. Never promote the success of a child to the parent.
x <- fresh("individual_jobs")
q <- prior("executions")
for (id in unique(x$parent)) {
  rows <- x[parent == id & state != "not reached"]
  text <- readLines(file.path(logs, paste0(id, ".log")), warn = FALSE)
  if (id %in% c("reserved","pooled")) labels <- sub("^Starting ", "", grep("^Starting ", text, value = TRUE))
  else if (id == "checks_locus") {
    labels <- sub("^Start ([^ ]+).*", "verified_\\1", grep("^Start ", text, value = TRUE))
    stopifnot("Failed stages 1" %in% text, "Failed pif_spread 1" %in% text)
  } else if (id == "pif_reserved") {
    actions <- grep("^[0-9T:Z-]+ (maps|test|tail|compare) (all|holdout)$", text, value = TRUE)
    labels <- paste0("pif_final_", sub(" ", "_", sub("^[^ ]+ ", "", actions)))
  } else labels <- sub("^.* ", "", grep("^[0-9T:Z-]+ [A-Za-z0-9_]+$", text, value = TRUE))
  if (!identical(labels, rows$label)) {
    print(list(parent = id, recorded = labels, expected = rows$label))
    stop("Inspect wrapper trace")
  }
  stopifnot(identical(rows$state, q$state[match(rows$label, q$label)]))
  cat(id, nrow(rows), "launched,", sum(rows$state == "completed"), "completed\n")
}
stopifnot(all(x[state == "not reached", parent] == "me1_driver"),
          !any(x[state == "not reached", label] %in% q$label),
          all(x[!is.na(later), later] %in% q[state == "completed", label]))
fail <- readLines(file.path(logs, "verified_pif_spread.log"))
stopifnot(any(grepl("NameError: name 'combinations' is not defined", fail, fixed = TRUE)))

# Verify release metadata against both the saved release record and all
# ten underlying file digests. No work is scheduled by this check.
ac <- jsonlite::read_json(file.path(logs, "ac_release.json"), simplifyVector = TRUE)
expected <- as.data.table(ac$complete)
seen <- new("acetylation_release.tsv")
fields <- names(expected)
compare_tables("29pr06_ac", seen[, ..fields], expected, "run")
evidence <- new("acetylation_status.tsv")
stopifnot(evidence$last == ac$last, evidence$status_sha == ac$status_sha)
for (i in seq_len(nrow(expected))) {
  file <- file.path(dirname(retained), "fragments", paste0(expected$run[i], ".parquet"))
  stopifnot(digest::digest(file = file, algo = "sha256") == expected$parquet_sha[i])
}
settings <- new("esc_pilot_settings.tsv")
stopifnot(nrow(settings) == 12L, identical(settings$predicted, settings$recorded),
          identical(settings$recorded, rep(c(1L,3L), c(4,8))))
cat("All twelve pilot thread settings agree.\n")

# Every repeated series has distinct input limits and terminal evidence.
expected <- list(adult = old("raw_me3_summary.tsv")$accession,
                 prepare = old("mask_h3k27_libraries.tsv")$run_accession[1],
                 paired = old("mask_subset_sources.tsv")$run,
                 normal = old("parmar_complete.tsv")$accession,
                 rna = old("within_rna_validation.tsv")$sample,
                 shipman = old("shipman_read_sources.tsv")$accession,
                 depleted = old("depletion_subset_full_verification.tsv")$accession,
                 esc_pilot = old("conway_hard_pilot_qc.tsv")$run,
                 esc_full = old("conway_ev_available.tsv")$run)
observed <- new("checkpoint_profiles.tsv")
expected <- rbindlist(lapply(expected, function(x) data.table(sample = x)), idcol = "name")
compare_tables("29pr07_profiles", observed, expected, c("name", "sample"))
check <- fresh("checkpoint_calls")
check <- check[q, on = "label", nomatch = NULL]
stopifnot(nrow(check) == 503L, all(check$state == check$i.state))
print(check[, .(calls = .N, printed_finish = sum(signal == "finished", na.rm = TRUE)), by = name])
stopifnot(check[label == "esc_full_step_124", signal] == "deferred at collection boundary",
          all(check[name == "prepare", signal] == "more"))
probe <- readLines(file.path(logs, "mask_verify.log"))
stopifnot(length(grep("^( +)?(hard|full) +SRR37101551 +5000 +5000 ", probe)) == 2L)

# Markdown source order depends on directory traversal. Compare local
# targets, classifications, line numbers and multiplicity exactly.
now <- fresh("documents/document_links")
then <- prior("document_links")
compare_tables("29pr08_links", now, then, c("document", "line", "target", "check"), unique_key = FALSE)
for (name in c("unresolved_links", "links_for_review")) {
  first <- fresh(file.path("documents", name))
  second <- prior(name)
  stopifnot(!nrow(first), !nrow(second), identical(names(first), names(second)))
}
counts <- new("documents/totals.tsv")
closed <- readLines(file.path(logs, "closed_jobs.txt"))
stopifnot(with(counts, paste("relative links checked", initial, "unresolved", absent)) %in% closed,
          with(counts, paste("Documents", documents, "relative links", checked, "heading and path issues",
                             issues, "external URL strings", external)) %in% closed)
syntax <- new("documents/syntax_snapshots.tsv.gz")
for (id in setdiff(unique(syntax$label), "closed_jobs")) {
  text <- trimws(readLines(file.path(logs, paste0(id, ".txt"))))
  language <- c(sh = "Shell", py = "Python", R = "R")
  for (suffix in names(language)) {
    n <- syntax[label == id & language == suffix, .N]
    stopifnot(paste(language[[suffix]], "scripts parsed:", n) %in% text)
  }
  stopifnot("Private output directory test passed" %in% text)
}
final <- new("documents/current_syntax.tsv")
stopifnot(all(syntax[label %in% c("closed_jobs", "loop_path_syntax"), same]),
          sum(final$parsed, na.rm = TRUE) == 365L, all(final[is.na(parsed), language] == "cpp"))
folders <- new("documents/directory_test.tsv")
stopifnot(identical(folders$exit, c(1L,0L)), identical(folders$exists, c(FALSE,TRUE)))
cat("All document, syntax and isolated working directory checks complete.\n")
