# 94_claims/section_94q23_final_issues.R
# Which qualifications changed after the second reviewer read the 70 proposed edits?
# Unit    A quoted statement identified by its review ID
# Inputs  Archived final_factcheck records, verifier decisions and the version at f162843
# Outputs 94_claims/tables/final/ with both independent lists and the matched recommendations
# From research/R run   Rscript 94_claims/section_94q23_final_issues.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/archive.R")
source("94_claims/review_records.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
root <- "../reviews/opus_audit/final_factcheck"
first <- read_records(file.path(root, "code/build_issues.py"))
second <- read_records(file.path(root, "verify/code/verdicts.py"))
documents <- c("OPUS_REPORT.md", "reviews/opus_audit/SUMMARY.md")
version <- "f162843"

# 94q23.1  Recover the hand-entered records without running either writer
# A "minor" issue and a "confirmed" verdict refer to different judgments.
# The first names severity. The second addresses the proposed replacement.
constants <- lapply(setNames(c("R", "S", "A"), c("R", "S", "A")), function(k) {
  record_value(assigned_record(first, k))
})
first_records <- record_value(assigned_record(first, "ISSUES"), constants)
issues <- bind_rows(lapply(first_records, as.data.frame))
stopifnot(!anyDuplicated(issues$id), setequal(issues$file, documents))
second_records <- record_value(assigned_record(second, "V"), list(C = "confirmed", P = "partly"))
verdicts <- bind_rows(lapply(second_records, function(x) {
  data.frame(id = x[[1]], verdict = x[[2]], reason = x[[3]], corrected_replacement = x[[4]])
}))
stopifnot(!anyDuplicated(verdicts$id))
print(count(issues, file, severity))
print(count(verdicts, verdict))
write_review(issues, file.path(out, "issues.tsv"))
write_review(verdicts, file.path(out, "verdicts.tsv"))

# 94q23.2  Link by ID, never by row number
# Several summary records are out of sequence. A positional join would
# attach the wrong replacement even if the two lists had the same length.
issues$issue_row <- seq_len(nrow(issues))
verdicts$verdict_row <- seq_len(nrow(verdicts))
unmatched <- bind_rows(anti_join(issues, verdicts, by = "id") %>% select(id),
                       anti_join(verdicts, issues, by = "id") %>% select(id))
if (nrow(unmatched)) {
  print(unmatched)
  stop("Unmatched review ID")
}
joint <- left_join(issues, verdicts, by = "id", relationship = "one-to-one") %>%
  mutate(selected = coalesce(corrected_replacement, replacement),
         kind = case_when(id == "S06" ~ "join table rows", !nzchar(selected) ~ "delete wording",
                          TRUE ~ "replace phrase"))
print(filter(joint, issue_row != verdict_row) %>% select(id, issue_row, verdict_row))

# 94q23.3  Require a unique literal quote in the audited document
# Indentation and bullet or pipe markers affect Markdown structure. A
# line deleted in full has no replacement prefix to validate.
text <- setNames(lapply(documents, function(file) archive_lines(version, file)), documents)
prefix <- function(s) {
  pos <- regexpr("^ *(?:- |\\| |[0-9]\\. )?", s, perl = TRUE)
  regmatches(s, pos)
}
locate <- function(file, quote) {
  document <- text[[file]]
  hits <- gregexpr(quote, document, fixed = TRUE)
  counts <- vapply(hits, function(index) if (index[1] < 0) 0L else length(index), integer(1))
  data.frame(occurrences = sum(counts), line = which(counts > 0)[1])
}
positions <- bind_rows(Map(locate, joint$file, joint$quote))
recommendations <- bind_cols(joint, positions) %>%
  mutate(marker = prefix(quote), marker_after = prefix(selected),
         valid_marker = !nzchar(selected) | marker == marker_after)
problems <- filter(recommendations, occurrences != 1L | !valid_marker)
if (nrow(problems)) {
  print(select(problems, id, file, line, occurrences, marker, marker_after))
  stop("A statement is no longer uniquely located or the proposed marker changed")
}
print(count(recommendations, kind))
write_review(recommendations, file.path(out, "recommendations.tsv"))
cat("Saved", nrow(recommendations), "ID-linked decisions in", out, "\n")
