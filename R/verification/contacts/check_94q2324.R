# Rscript verification/contacts/check_94q2324.R
# Compare all statements and verdicts independently of input row order.
# Test the two archived source hashes, applied text and blank-line fix.
source("verification/contacts/compare.R")
source("94_claims/archive.R")
root <- "../reviews/opus_audit/final_factcheck"
out <- "94_claims/tables/final"
text_table <- function(path) as.data.table(read.delim(path, quote = "\"", comment.char = "",
                        colClasses = "character", na.strings = NULL, check.names = FALSE))
checks <- list()
issues <- text_table(file.path(out, "issues.tsv"))
verdicts <- text_table(file.path(out, "verdicts.tsv"))
original <- as.data.table(jsonlite::fromJSON(file.path(root, "issues.json")))
reviews <- as.data.table(jsonlite::fromJSON(file.path(root, "verify/verdicts.json")))
verdicts[!nzchar(corrected_replacement), corrected_replacement := NA_character_]
checks$tsv <- check_columns(issues, text_table(file.path(root, "issues.tsv")), "issue TSV", "id")
checks$json <- check_columns(issues, original, "issue JSON", "id")
checks$verdicts <- check_columns(verdicts, reviews, "verdict JSON", "id")
joined <- text_table(file.path(out, "recommendations.tsv"))
paired <- merge(original, reviews, by = "id", all = TRUE)
paired[, selected := ifelse(is.na(corrected_replacement), replacement, corrected_replacement)]
checks$recommend <- check_columns(joined, paired, "review-specific recommendations", "id",
        c("file", "quote", "verdict", "reason", "selected"))
stopifnot(nrow(joined) == 70L, joined[, sum(issue_row != verdict_row)] == 11L,
          joined[verdict == "confirmed", .N] == 45L, joined[severity == "minor", .N] == 45L,
          !any(joined$valid_marker != "TRUE"), all(joined$occurrences == "1"))
md5 <- function(id, p) unname(tools::md5sum(archive_copy(id, p)))
hash_log <- readLines(file.path(root, "logs/build_issues.log"))
verifier_log <- readLines(file.path(root, "verify/logs/verdicts.log"))
checks$hashes <- check_columns(data.frame(md5 = vapply(unique(issues$file),
        function(path) md5("f162843", path), "")),
  data.frame(md5 = sub("^.*md5 ", "", hash_log[1:2])), "frozen quote files")
stopifnot(identical(sub(" md5 ", " ", hash_log[1:2], fixed = TRUE), verifier_log[1:2]),
          unname(tools::md5sum(file.path(root, "issues.json"))) == sub("^issues.json ", "", verifier_log[3]))
measured <- text_table(file.path(out, "application.tsv"))
measure_digests <- data.frame(file = measured$file,
    applied_md5 = vapply(measured$file, function(file) md5("698e871", file), ""))
checks$application <- check_columns(measured, measure_digests, "applied file bytes", "file")
stopifnot(measured[file != "OPUS_REPORT.md", applied_md5 == candidate_md5])
additional <- text_table(file.path(out, "additional_changes.tsv"))
stopifnot(nrow(additional) == 2L, identical(additional$line, c("51", "61")),
          all(grepl("RING1B", additional$used, fixed = TRUE)))
# Reconstruct the final report independently by first replacing complete
# groups of same-line spans from right to left. Apply only the two
# documented author refinements at their original locations.
report <- archive_lines("f162843", "OPUS_REPORT.md")
for (idx in unique(joined[file == "OPUS_REPORT.md", line])) {
  records <- joined[file == "OPUS_REPORT.md" & line == idx]
  j <- as.integer(idx)
  starts <- vapply(records$quote, function(text) as.integer(regexpr(text, report[j], fixed = TRUE)),
                    integer(1), USE.NAMES = FALSE)
  stopifnot(all(starts > 0))
  for (k in order(starts, decreasing = TRUE))
    report[j] <- paste0(substr(report[j], 1, starts[k] - 1L), records$selected[k],
                        substring(report[j], starts[k] + nchar(records$quote[k])))
}
check <- as.integer(additional$line)
stopifnot(identical(report[check], additional$proposed))
report[check] <- additional$used
stopifnot(identical(report, archive_lines("698e871", "OPUS_REPORT.md")))
summary <- archive_lines("698e871", "reviews/opus_audit/SUMMARY.md")
at <- grep(joined[id == "S06", quote], summary, fixed = TRUE)
stopifnot(length(at) == 1L, startsWith(summary[at - 1L], "|"), !nzchar(report[15L]))
write_comparisons(checks, "94q2324.tsv")
