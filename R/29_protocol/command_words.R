# 29_protocol/command_words.R
# Read only the simple bash %q escaping in these command logs. This
# parser never executes a command. Reject an unexpected quoting form.
recorded_roots <- c(ASTRA_ROOT = "/data2/codex",
                    MARINER = "/data2/codex/work/environments/mariner_env",
                    PC = "/data2/codex/research/investigations/polycomb",
                    PCWORK = "/data2/codex/work/retained/polycomb",
                    PY = "/data2/codex/work/environments/astra/bin/python",
                    TMPDIR = "/data2/codex/work/scratch/polycomb")
command_words <- function(text) {
  if (grepl("(^|[^\\\\])['\"]", text, perl = TRUE)) stop("Inspect quoted argument ", text)
  pieces <- gregexpr("(?:\\\\.|[^[:space:]\\\\])+", text, perl = TRUE)
  gsub("\\\\(.)", "\\1", regmatches(text, pieces)[[1]], perl = TRUE)
}

# Remove only the leading scheduling priority and replace paths from
# longest to shortest. Keep all scientific options and positional inputs.
normalize_command <- function(text) {
  words <- command_words(text)
  if (identical(head(words, 2), c("nice", "-n"))) words <- words[-(1:3)]
  for (key in names(recorded_roots)[order(-nchar(recorded_roots))])
    words <- gsub(recorded_roots[[key]], paste0("$", key), words, fixed = TRUE)
  paste(words, collapse = " ")
}

# Some command strings contain literal quotation marks. Use base R's
# doubled-quote decoding for these TSVs.
read_history <- function(path) {
  as.data.table(read.delim(path, check.names = FALSE, quote = "\"", colClasses = "character",
                           na.strings = c("NA", ""), fileEncoding = "UTF-8"))
}
