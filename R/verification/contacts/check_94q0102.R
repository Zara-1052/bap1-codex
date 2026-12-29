# Rscript verification/contacts/check_94q0102.R
# No current report lines are substituted for the frozen line numbers.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
prior <- "../reviews/opus_audit/factcheck"
records <- "94_claims/tables/records"
checks <- list()
file <- "numeric_tokens.tsv"
checks$tokens <- check_columns(fread(file.path(records, file), quote = "", colClasses = "character"),
  fread(file.path(prior, file), quote = "", colClasses = "character"), "all tokens in order")
stopifnot(length(unique(tools::md5sum(file.path(c(records, prior), file)))) == 1L)
data <- function(path) read.delim(path, quote = "\"", colClasses = "character",
                                   comment.char = "", na.strings = NULL, check.names = FALSE)
first <- data(file.path(records, "statements.tsv"))
checks$statements <- check_columns(first, data(file.path(prior, "factcheck.tsv")), "all written fields")
earlier <- data(file.path(prior, "coverage.tsv"))
earlier$covered <- toupper(earlier$covered)
checks$lines <- check_columns(data(file.path(records, "coverage.tsv")), earlier, "77 original report lines")
counts <- fread(file.path(records, "statement_counts.tsv"))
logged <- readLines(file.path(prior, "logs/build_factcheck.log"))
versions <- grep("^[0-9]+ rows;", logged, value = TRUE)
parse_count <- function(text) unlist(jsonlite::fromJSON(chartr("'", '"', text)))
runs <- rbindlist(lapply(seq_along(versions), function(i) {
  total <- as.integer(sub(" rows;.*", "", versions[i]))
  sections <- strsplit(sub("^[0-9]+ rows; ", "", versions[i]), "; severity ", fixed = TRUE)[[1]]
  status <- parse_count(sections[1])
  severity <- parse_count(sections[2])
  stopifnot(sum(status) == total)
  data.table(run = i, total, kind = c(rep("status", length(status)), rep("severity", length(severity))),
             value = c(names(status), names(severity)), n = c(status, severity))
}))
write_precise(runs, "verification/contacts/94q02_versions.tsv")
checks$status <- check_columns(counts[, .(n = sum(n)), by = .(value = status)],
  runs[run == 3 & kind == "status", .(value, n)], "builder status", "value")
checks$severity <- check_columns(counts[nzchar(severity), .(n = sum(n)), by = .(value = severity)],
  runs[run == 3 & kind == "severity", .(value, n)], "builder severity", "value")
# The second reviewer counted only mismatch/partly rows when summarizing severity.
verifier <- readLines(file.path(prior, "verify/logs/v_links_counts.log"))
for (field in c("status", "severity")) {
  z <- if (field == "status") first else first[first$status %in% c("mismatch", "partly"), ]
  totals <- table(z[[field]])
  scope <- if (field == "status") seq_len(grep("^severity among", verifier) - 1L) else grep("^severity among", verifier):length(verifier)
  logged <- vapply(names(totals), function(label) {
    line <- grep(paste0("^", label, " +[0-9]+$"), verifier[scope], value = TRUE)
    stopifnot(length(line) == 1L)
    as.integer(sub("^.* ", "", tail(line, 1)))
  }, integer(1))
  checks[[paste("secondary", field)]] <- check_columns(data.frame(n = as.integer(totals)),
    data.frame(n = unname(logged)), paste("verifier", field))
}
frozen <- fread(file.path(records, "frozen_inputs.tsv"))
checks$freeze <- check_columns(data.frame(md5 = frozen$md5), data.frame(md5 = frozen$expected), "frozen bytes")
stopifnot(nrow(frozen) == 11L)
write_comparisons(checks, "94q0102.tsv")
