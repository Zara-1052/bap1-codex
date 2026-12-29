# 94_claims/section_94q01_versions.R
# Which statements did the first review actually check?
# Unit    One numerical token on a specific line in a dated document
# Inputs  Earlier Git objects, commit map and the 16:15 UTC freeze record
# Outputs 94_claims/tables/records/ with interpreted versions, hashes and the 1st token list
# From research/R run   Rscript 94_claims/section_94q01_versions.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/archive.R")
out <- "94_claims/tables/records"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
record <- "../reviews/opus_audit/factcheck/frozen_versions.txt"
documents <- c(R = "OPUS_REPORT.md", H = "OPUS_HANDOFF.md",
               U = "investigations/ub_composition/README.md",
               P = "investigations/ub_composition/REPRODUCE.md")
versions <- c(freeze = "9f8c747", links = "66f9a0f", verifier = "37c62a1",
              prior_to_docfix = "f00e3b7", docfix = "0de7162", second_check = "567546c",
              final_first = "f29e5be", final_read = "f162843", before_changes = "7de1ab3",
              changes = "698e871", register = "80fad6d", last_report = "83d1b12")

# 94q01.1  Require the same bytes, even after commit IDs changed
# The original scratch copies are absent. Eleven hashes identify the
# four documents, two figure sources, two PNGs and three other records.
ledger <- readLines(record)
checksums <- unique(grep("^[a-f0-9]{32}  ", ledger, value = TRUE))
inputs <- data.frame(file = substring(checksums, 35), expected = substr(checksums, 1, 32))
bytes <- vapply(inputs$file, function(p) archive_copy(versions["freeze"], p), "")
inputs$md5 <- unname(tools::md5sum(bytes))
if (any(inputs$expected != inputs$md5)) {
  print(filter(inputs, expected != md5))
  stop("A file differs from the audited version")
}
print(inputs)
history <- bind_rows(lapply(names(versions), function(step) {
  earlier <- versions[[step]]
  held <- original_version(earlier)
  time <- git_read(c("show", "-s", "--format=%cI", held))
  data.frame(step, prefix = earlier, archived = held, time)
}))
print(history)
write_review(inputs, file.path(out, "frozen_inputs.tsv"))
write_review(history, file.path(out, "versions.tsv"))

# 94q01.2  Extract numeric tokens, including possible false positives
# Removing inline code and link destinations prevents accession and path
# numbers from dominating the checklist. Digits in names still remain here.
extract_values <- function(doc) {
  lines <- readLines(bytes[[documents[[doc]]]], encoding = "UTF-8")
  prose <- gsub("\\]\\([^)]*\\)", "]", lines, perl = TRUE)
  prose <- gsub("`[^`]*`", "", prose, perl = TRUE)
  tokens <- regmatches(prose, gregexpr("[−+\\-]?\\d[\\d,]*(?:\\.\\d+)?%?", prose, perl = TRUE))
  idx <- rep(seq_along(lines), lengths(tokens))
  data.frame(doc, line = idx, token = unlist(tokens),
             context = gsub("\t", " ", substr(trimws(prose[idx]), 1, 160), fixed = TRUE))
}
report <- extract_values("R")
print(head(report, 4))
tokens <- bind_rows(report, extract_values("H"), extract_values("U"), extract_values("P"))
print(count(tokens, doc))
# The archival token table is literal tab-delimited text without CSV quotes.
stopifnot(!any(grepl("\t", tokens$context)))
write.table(tokens, file.path(out, "numeric_tokens.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("Saved", nrow(tokens), "tokens and the dated sources in", out, "\n")
