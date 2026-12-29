# Rscript verification/contacts/check_94q1920.R
# Wording, targets, membership, the chosen sentence and display decisions
# must agree exactly. Compare all matching lengths before rounding.
source("verification/contacts/compare.R")
source("shared/formats.R")
out <- "94_claims/tables/records"
prior <- "../reviews/opus_audit/docfix/verify/results"
read_chars <- function(path) as.data.table(read.delim(path, quote = "\"", colClasses = "character",
   check.names = FALSE, comment.char = "", na.strings = NULL))
checks <- list()
passages <- read_chars(file.path(out, "paired_wording.tsv"))
reference <- read_chars(file.path(prior, "concordance.tsv"))
reference[, `:=`(in_README = toupper(in_README), in_REPORT = toupper(in_REPORT))]
for (label in c("revision", "rerun")) {
  measured <- passages[version == label]
  checks[[label]] <- check_columns(measured, reference, paste(label, "passages"), keys = "quantity")
}
stopifnot(setequal(read_chars(file.path(out, "symbol_changes.tsv"))$quantity, c("IgG enrichment", "chr8 haplotype")))
observed <- read_chars(file.path(out, "wording_updates.tsv"))
record <- read_chars(file.path(prior, "factcheck_application.tsv"))
for (x in list(record, observed)) {
  set(x, j = "new_present", value = as.logical(x$new_present))
  set(x, j = "best_old_ratio", value = round(as.numeric(x$best_old_ratio), 3))
}
checks$replacement <- check_columns(observed, record, "all proposed word changes", c("row", "target"))
visible <- observed[as.logical(visible) != new_present]
stopifnot(nrow(visible) == 1L, visible$row == 105L, visible$target == "U")
# The old file retained only the winning sentence. Check all candidate
# scores with a direct call to the original text-alignment library.
difflib <- reticulate::import("difflib", convert = FALSE)
scores <- fread(file.path(out, "sentence_scores.tsv.gz"))
sentences <- read_chars(file.path(out, "sentences.tsv"))
facts <- read_chars(file.path(out, "statements.tsv"))
normalize <- function(x) {
  x <- gsub("[−–—]", "-", x)
  x <- chartr("’‘“”\u00a0", "''\"\" ", x)
  trimws(gsub("\\s+", " ", x, perl = TRUE))
}
checks$all <- rbindlist(lapply(sort(unique(scores$row)), function(i) {
  statement <- normalize(facts$statement[i])
  text <- sentences$text
  value <- vapply(text, function(s) reticulate::py_to_r(difflib$SequenceMatcher(NULL, statement, s)$ratio()),
                  numeric(1), USE.NAMES = FALSE)
  reference <- data.table(row = i, sentence = as.integer(sentences$sentence), ratio = value,
    common = round(value * (nchar(statement) + nchar(text)) / 2))
  check_columns(scores[row == i], reference, paste("proposal", i), c("row", "sentence"),
                tolerance = 1e-15, exact = "common")
}))
print(passages[, .(both = sum(in_REPORT == "TRUE" & in_README == "TRUE"), n = .N), by = version])
print(nrow(scores))
write_comparisons(checks, "94q1920.tsv")
