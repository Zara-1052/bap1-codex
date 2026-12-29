# 94_claims/section_94q20_replacements.R
# Which proposed wording appeared in the study note or reproduction guide?
# Unit    One candidate replacement and its most similar earlier statement
# Inputs  94q02 written assessments, the revised files at 0de7162 and 567546c
# Outputs 94_claims/tables/records/ with sentence-level matches and literal replacement checks
# From research/R run   Rscript 94_claims/section_94q20_replacements.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/archive.R")
source("94_claims/matching_text.R")
source("shared/precision.R")
out <- "94_claims/tables/records"
facts <- read.delim(file.path(out, "statements.tsv"), quote = "\"", colClasses = "character",
                    comment.char = "", na.strings = NULL)
docs <- c(U = "investigations/ub_composition/README.md", P = "investigations/ub_composition/REPRODUCE.md")
normalize <- function(text) {
  text <- gsub("[−–—]", "-", text)
  text <- chartr("’‘“”\u00a0", "''\"\" ", text)
  trimws(gsub("\\s+", " ", text, perl = TRUE))
}
text <- vapply(docs, function(file) normalize(paste(archive_lines("0de7162", file), collapse = "\n")), "")
rerun <- vapply(docs, function(file) normalize(paste(archive_lines("567546c", file), collapse = "\n")), "")
stopifnot(identical(text, rerun))

# 94q20.1  One assessment can name both documents
# Recover the two separate phrases in row 105. The original search also
# tried report-only wording in U. Record that wider scope explicitly.
requests <- facts %>% mutate(row = row_number(), replacement = trimws(replacement)) %>%
  filter(nzchar(replacement))
targets <- function(row) {
  d <- requests[requests$row == row, ]
  loc <- d$location
  scope <- c(if (grepl("U l", loc, fixed = TRUE)) "U", if (grepl("P l", loc, fixed = TRUE)) "P")
  parts <- regmatches(d$replacement, gregexpr('(U|P) l[.]\\d+: "[^"]+"', d$replacement, perl = TRUE))[[1]]
  if (length(parts)) {
    destination <- substr(parts, 1, 1)
    phrase <- sub('^[^"]+"([^"]+)"$', "\\1", parts)
  } else {
    destination <- if (length(scope)) scope else "U"
    phrase <- d$replacement
  }
  data.frame(row, location = loc, target = destination, in_scope = if (length(scope)) "yes" else "no (R only)",
             statement = d$statement, replacement = phrase)
}
todo <- bind_rows(lapply(requests$row, targets))
print(filter(todo, row == 105))
matches <- function(needle, document) {
  query <- normalize(needle)
  shorter <- sub("^(\\|\\s*|\\d+\\.\\s*)", "", query, perl = TRUE)
  shorter <- trimws(sub("[.|]+$", "", shorter))
  grepl(query, document, fixed = TRUE) || grepl(shorter, document, fixed = TRUE)
}
todo$new_present <- mapply(matches, todo$replacement, text[todo$target], USE.NAMES = FALSE)
# Row 105 in U embeds a Markdown link. Test visible text without changing
# the original literal decisions. A shorter sentence may need manual review.
visible <- gsub("\\[([^\\]]+)\\]\\([^)]*\\)", "\\1", text, perl = TRUE)
phrases <- gsub("\\[([^\\]]+)\\]\\([^)]*\\)", "\\1", todo$replacement, perl = TRUE)
todo$visible <- mapply(matches, phrases, visible[todo$target], USE.NAMES = FALSE)
print(filter(todo, new_present != visible) %>% select(row, target, new_present, visible))

# 94q20.2  Search for nearby wording that might still need qualification
# As in the verifier, compare with the study note even for entries that
# target the reproduction guide. A high ratio does not prove that a
# superseded interpretation survived. Check the sentence itself.
sentences <- trimws(strsplit(text[["U"]], "(?<=[.;:])\\s+|\n", perl = TRUE)[[1]])
sentences <- sentences[nchar(sentences) > 15]
indexed <- lapply(sentences, index_sentence)
score_sentences <- function(number) {
  statement <- normalize(facts$statement[number])
  code <- utf8ToInt(statement)
  a <- list(code = code, key = as.character(code))
  common <- vapply(indexed, function(b) matching_characters(a, b), integer(1))
  ratio <- 2 * common / (nchar(statement) + nchar(sentences))
  data.frame(row = number, sentence = seq_along(sentences), common, ratio)
}
scores <- bind_rows(lapply(requests$row, score_sentences))
ranked <- scores %>% mutate(wording = sentences[sentence]) %>% group_by(row) %>%
  # Reverse the lexical tie break as in max((ratio, sentence)).
  group_modify(function(d, key) {
    tied <- filter(d, ratio == max(ratio))
    tied[order(tied$wording, decreasing = TRUE, method = "radix")[1], ]
  }) %>% ungroup() %>%
  transmute(row, best_old_ratio = ratio, best_old_sentence = substr(wording, 1, 200))
found <- todo %>% left_join(ranked, by = "row", relationship = "many-to-one") %>%
  mutate(statement = substr(statement, 1, 200), replacement = substr(replacement, 1, 200))
print(count(found, in_scope, new_present, visible))
write_precise(scores, file.path(out, "sentence_scores.tsv.gz"))
write_review(data.frame(sentence = seq_along(sentences), text = sentences), file.path(out, "sentences.tsv"))
write_precise(found, file.path(out, "wording_updates.tsv"))
cat("Saved", nrow(found), "replacement checks in", out, "\n")
