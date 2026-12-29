# 93_rechecks/section_93f2_replication_language.R
# Does "replication" refer to a second group of mice or a second analysis?
# Unit    A text passage in one of the seven investigations or one line in the audit table
# Inputs  Study Markdown files under ../investigations and the two historical audit READMEs
# Outputs 93_rechecks/tables/roles/ with all matches, the original-length extracts and claim counts
# From research/R with the returned research tree run   Rscript 93_rechecks/section_93f2_replication_language.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
investigations <- "../investigations"
review <- "../reviews/opus_audit/astra_unreviewed"
out <- "93_rechecks/tables/roles"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
studies <- c("four_dna", "inside_genes", "perturbation_rna", "local_rna",
             "cerebellar_dnmt", "nsd_check", "asymmetry")
contexts <- ".{0,90}(independent|replicat|validat|confirm|separate sample).{0,90}"
limit <- 25L

# 93f2.1  Recover the recorded excerpts
# The historical file does not include the exact search command. This
# reconstruction scans each study's top-level notes, sorts the file, line
# and context strings together, and displays at most 25 matches per study.
# Matching "validation" or a filename does not establish replication.
passages <- function(relative_file) {
  lines <- readLines(file.path(investigations, relative_file), warn = FALSE)
  hits <- regmatches(lines, gregexpr(contexts, lines, ignore.case = TRUE, perl = TRUE))
  if (!sum(lengths(hits))) return(NULL)
  data.frame(file = relative_file, line = rep(seq_along(lines), lengths(hits)), excerpt = unlist(hits))
}
search_study <- function(study) {
  files <- list.files(file.path(investigations, study), pattern = "[.]md$")
  matches <- bind_rows(lapply(file.path(study, files), passages))
  text <- paste(matches$file, matches$line, matches$excerpt, sep = ":")
  matches <- matches[order(text, method = "radix"), ]
  transform(matches, study = study, printed = seq_len(nrow(matches)) <= limit)
}
all_matches <- bind_rows(lapply(studies, search_study))
tally <- all_matches %>% group_by(study) %>% summarise(found = n(), shown = sum(printed), .groups = "drop")
print(tally)
shown <- filter(all_matches, printed)
excerpts <- unlist(lapply(studies, function(study) {
  records <- shown[shown$study == study, ]
  c(paste("===", study), paste(records$file, records$line, records$excerpt, sep = ":"))
}), use.names = FALSE)
writeLines(excerpts, file.path(out, "replication_passages.txt"))
write_precise(all_matches, file.path(out, "all_passages.tsv.gz"))
write_precise(tally, file.path(out, "passage_counts.tsv"))

# 93f2.2  Inspect the complete Brd4 report
# The first 25 sorted hits can omit the key wording in CORE_BRD4.
# These specific references link to a matched raw analysis and to repeated
# rotations of the same baseline controls. Neither provides new mice.
brd4 <- readLines(file.path(investigations, "perturbation_rna/CORE_BRD4.md"))
targets <- c("Raw RNA replication", "Matched raw/pooled replication", "independent control-split replication")
statements <- bind_rows(lapply(targets, function(label) {
  n <- grep(label, brd4, fixed = TRUE)
  data.frame(label, line = n, text = brd4[n])
}))
print(select(statements, label, line))
write_precise(statements, file.path(out, "brd4_wording.tsv"))

# 93f2.3  Separate claim totals from table rows
# Some rows combine multiple chemical forms or ages. Keep the reported
# claim count separate from the number of individually locatable rows.
text <- readLines(file.path(review, "README.md"))
first <- grep("^\\| Study \\| Claim", text) + 2L
last <- grep("^\\*\\*Not reached", text) - 1L
locations <- intersect(first:last, which(startsWith(text, "|")))
columns <- strsplit(text[locations], "|", fixed = TRUE)
stopifnot(all(lengths(columns) == 6))
rows <- as.data.frame(t(vapply(columns, function(x) trimws(x[2:6]), character(5))))
names(rows) <- c("study", "claim", "result", "source_depth", "status")
rows$line <- locations
rows$category <- case_when(grepl("approximate", rows$status) ~ "approximate",
      grepl("second|after correction", rows$status) ~ "second", TRUE ~ "first")
counts <- count(rows, category, name = "table_rows")
opening <- grep("^\\| (Exact|Approximate|Not reached)", text, value = TRUE)
reported <- data.frame(category = c("first", "second", "approximate", "not reached"),
  claims = as.integer(vapply(strsplit(opening, "|", fixed = TRUE), function(x) trimws(x[3]), "")))
overview <- left_join(reported, counts, by = "category", relationship = "one-to-one")
print(overview)
cat("Reported reached", sum(overview$claims[overview$category != "not reached"]),
    "claims across", nrow(rows), "rows. Multiple numbers may share a row.\n")
write_precise(rows, file.path(out, "review_rows.tsv"))
write_precise(overview, file.path(out, "review_totals.tsv"))
cat("Saved the text and review comparisons in", out, "\n")
