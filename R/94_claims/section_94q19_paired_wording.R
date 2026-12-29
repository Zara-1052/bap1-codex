# 94_claims/section_94q19_paired_wording.R
# Did the revised study note and the report make the same numerical statements?
# Unit    One pair of literal passages about the same quantity in the two documents
# Inputs  Archived docfix and rerun revisions, 53 written passage pairs in the verification code
# Outputs 94_claims/tables/records/ with matching and lost passages across revisions
# From research/R run   Rscript 94_claims/section_94q19_paired_wording.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/archive.R")
source("94_claims/review_records.R")
out <- "94_claims/tables/records"
checks <- read_records("../reviews/opus_audit/docfix/verify/code/check_concordance.py")
readme <- "investigations/ub_composition/README.md"
report <- "OPUS_REPORT.md"
versions <- c(before = "f00e3b7", revision = "0de7162", rerun = "567546c", final = "83d1b12")

# 94q19.1  Decode the archived pair list without executing the program
# These are search phrases. Their presence tests consistency of wording.
# Numerical agreement with the measurements is a separate question.
quoted <- record_value(assigned_record(checks, "pairs"))
phrases <- bind_rows(lapply(quoted, function(x)
  data.frame(quantity = x[[1]], README_text = x[[2]], REPORT_text = x[[3]])))
stopifnot(!anyDuplicated(phrases$quantity))
print(head(phrases))
plain_text <- function(x) {
  x <- gsub("[−–—]", "-", x)
  x <- gsub("\u00a0", " ", x, fixed = TRUE)
  x <- gsub("→", "->", x, fixed = TRUE)
  gsub("\\s+", " ", x, perl = TRUE)
}
locate_phrase <- function(needles, document) {
  full <- plain_text(paste(document, collapse = "\n"))
  vapply(plain_text(needles), function(x) grepl(x, full, fixed = TRUE), TRUE, USE.NAMES = FALSE)
}
compare_text <- function(prefix, terms) {
  d <- terms
  d$in_README <- locate_phrase(terms$README_text, archive_lines(prefix, readme))
  d$in_REPORT <- locate_phrase(terms$REPORT_text, archive_lines(prefix, report))
  d
}

# 94q19.2  Check both dates, then identify superseded wording
tested <- bind_rows(lapply(versions, compare_text, terms = phrases), .id = "version")
print(count(tested, version, in_README, in_REPORT))
write_review(tested, file.path(out, "paired_wording.tsv"))

# 94q19.3  Diagnose the two earlier unsuccessful searches
# The original checker reported typing x and rho. Try those substitutions
# literally and record the affected search terms. The first program is lost.
ascii_terms <- phrases
for (field in c("README_text", "REPORT_text")) {
  ascii_terms[[field]] <- gsub("×", "x", ascii_terms[[field]], fixed = TRUE)
  ascii_terms[[field]] <- gsub("ρ", "rho", ascii_terms[[field]], fixed = TRUE)
}
missed <- compare_text(versions["revision"], ascii_terms) %>% filter(!in_README | !in_REPORT)
print(missed)
write_review(missed, file.path(out, "symbol_changes.tsv"))
cat("Saved the archived phrase pairs across four versions in", out, "\n")
