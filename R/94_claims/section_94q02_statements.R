# 94_claims/section_94q02_statements.R
# Which reported numerical passages received individual checks?
# Unit    One written assessment or report line at the original 16:15 freeze
# Inputs  Original statement records, report at 9f8c747 and the 94q01 freeze
# Outputs 94_claims/tables/records/ with the statement list, its coverage and counts
# From research/R run   Rscript 94_claims/section_94q02_statements.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/archive.R")
source("94_claims/review_records.R")
out <- "94_claims/tables/records"
program <- read_records("../reviews/opus_audit/factcheck/code/build_factcheck.py")
history <- read.delim(file.path(out, "versions.tsv"))
report <- archive_lines(history$prefix[history$step == "freeze"], "OPUS_REPORT.md")

# 94q02.1  Recover the original judgments, independently of recomputation
# Each record was entered by hand. "match_secondary" indicates review of
# another report. That status alone cannot establish numerical agreement.
constants <- list(UB = record_value(assigned_record(program, "UB")))
entries <- Filter(function(node) node$tag == "Expr" && identical(node$value$func$id, "r"), program)
read_entry <- function(node) {
  call <- node$value
  fields <- c("statement", "location", "source", "status", "note", "replacement", "severity")
  row <- setNames(rep("", length(fields)), fields)
  row[seq_along(call$args)] <- vapply(call$args, record_value, "", constants = constants)
  for (argument in call$keywords) row[argument$arg] <- record_value(argument$value, constants)
  stopifnot(identical(names(row), fields))
  as.data.frame(as.list(row), stringsAsFactors = FALSE)
}
statements <- bind_rows(lapply(entries, read_entry)) %>%
  select(statement, location, source, status, severity, note, replacement)
flagged <- filter(statements, status %in% c("mismatch", "partly"))
stopifnot(all(nzchar(flagged$replacement)))
print(count(statements, status))
print(count(flagged, severity))
write_review(statements, file.path(out, "statements.tsv"), ending = "\r\n")
write_review(count(statements, status, severity), file.path(out, "statement_counts.tsv"))

# 94q02.2  Match each cited report location to individual lines
# Include abbreviated ranges only in references beginning with the report.
# Multiple judgments may refer to one line. Store those links before counting.
expand_reference <- function(s, id) {
  pattern <- if (startsWith(trimws(s), "R")) "(?:R |[,;]\\s*)l\\.\\d+(?:-\\d+)?" else "R l\\.\\d+(?:-\\d+)?"
  locations <- regmatches(s, gregexpr(pattern, s, perl = TRUE))[[1]]
  if (!length(locations)) return(NULL)
  bind_rows(lapply(locations, function(cite) {
    endpoint <- as.integer(strsplit(sub("^.*l\\.", "", cite), "-", fixed = TRUE)[[1]])
    data.frame(statement = id, cite, line = seq.int(endpoint[1], tail(endpoint, 1)))
  }))
}
cited <- bind_rows(Map(expand_reference, statements$location, seq_len(nrow(statements))))
write_review(cited, file.path(out, "report_references.tsv"))

# 94q02.3  Recover the stricter numerical checklist
# The original screen removed common assay labels, dates, collection
# numbers and headings in this exact order. A token is evidence of a
# number's presence, not evidence that the number was correct.
remove <- c("H\\d[A-Z0-9]*(?:K\\d+)?(?:ub|ac|me\\d|ac)?\\w*", "\\bRING1B\\b",
   "\\b(?:19|20)\\d\\d(?:-\\d\\d-\\d\\d)?\\b", "\\bP\\d+\\b", "\\bchr\\d+\\b",
   "Figures?\\s+\\S+", "\\bl\\.\\s?\\d+", "\\b[OFS]\\d\\b", "\\b\\d[A-Z]\\b",
   "5\\.5|5\\.2|4\\.8", "\\bmm10\\b", "\\d\\d:\\d\\d", "Ctrl\\d|Mut\\d",
   "4632e8ff\\S*", "\\[[^\\]]*\\]\\([^)]*\\)", "`[^`]*`", "Hox[a-d]?\\d*",
   "\\bpair \\d\\b", "^\\s*\\|?\\s*\\d\\s*\\|", "^\\s*\\d+\\.", "\\bv\\d\\b",
   "\\b\\d+ v \\d+\\b", "\\(\\d\\)")
text <- report
for (pattern in remove) text <- gsub(pattern, " ", text, perl = TRUE)
raw <- regmatches(text, gregexpr("[−+\\-]?\\d+(?:[.,]\\d+)?\\s?%?|×\\d", text, perl = TRUE))
values <- lapply(raw, function(z) grep("[.,%×]|\\d\\d", z, perl = TRUE, value = TRUE))
selected <- which(lengths(values) > 0)
coverage <- data.frame(line = selected, values = vapply(values[selected], paste, "", collapse = " "),
     covered = selected %in% cited$line, text = substr(trimws(report[selected]), 1, 140))
print(filter(coverage, !covered))
write_review(coverage, file.path(out, "coverage.tsv"))
cat("Saved", nrow(statements), "statements covering", sum(coverage$covered), "of",
    nrow(coverage), "candidate report lines in", out, "\n")
