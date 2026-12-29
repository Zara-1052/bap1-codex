# 29_protocol/section_29pr08_source_links.R
# Can a reader follow the original biological claims back to the cited measurements?
# Unit    one local target at one line in the original Markdown record
# Inputs  original Polycomb notes and 29pr01 file inventory
# Outputs path checks, heading checks and counts of unresolved or external links
# From research/R in mariner_env run
# Rscript 29_protocol/section_29pr08_source_links.R

library(data.table)
setDTthreads(1L)
original <- "../investigations/polycomb"
logs <- file.path(original, "logs")
out <- "29_protocol/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
roster <- fread(file.path(out, "sync.tsv"))
docs <- roster[endsWith(path, ".md") & !startsWith(path, "earlier/"), path]
dest <- file.path(out, "documents")
dir.create(dest, showWarnings = FALSE)
fence <- strrep(intToUtf8(96L), 3L)

# 1. The earlier check looked only at top-level notes and paths, even
# inside examples. The more detailed check also visited the nested
# rebalance guide and excluded fenced code before checking headings.
read_document <- function(path) {
  lines <- readLines(file.path(original, path))
  edge <- startsWith(trimws(lines), fence)
  if (sum(edge) %% 2L) stop("Unclosed code block in ", path)
  data.table(document = path, line = seq_along(lines), text = lines,
             prose = !edge & cumsum(edge) %% 2L == 0L)
}
content <- rbindlist(lapply(docs, read_document))
matches <- gregexpr("[]][(][^[:space:])]+[)]", content$text)
links <- regmatches(content$text, matches)
references <- content[rep(seq_len(.N), lengths(links)), .(document, line, prose)]
references[, target := sub("[)]$", "", sub("^[]][(]", "", unlist(links)))]
references[, external := grepl("^https?://", target)]
flat <- references[!grepl("/", document) & !external & !grepl("^(mailto:|#)", target)]
flat[, path := utils::URLdecode(sub("#.*", "", target))]
missing <- flat[!file.exists(file.path(original, path)), .(document, line, path)]
fwrite(missing, file.path(dest, "unresolved_links.tsv"), sep = "\t")

# 2. Build a set of heading identifiers per document. Duplicate headings
# receive numeric suffixes in their physical order.
heading_id <- function(title) {
  title <- gsub("\\[([^]]*)\\]\\([^)]*\\)", "\\1", title, perl = TRUE)
  plain <- trimws(tolower(gsub("<[^>]+>", "", title)))
  gsub(" ", "-", gsub("(*UCP)[^\\w -]", "", plain, perl = TRUE), fixed = TRUE)
}
number_occurrences <- function(labels) {
  used <- character()
  for (label in labels) {
    current <- label
    n <- 0L
    while (current %in% used) {
      n <- n + 1L
      current <- paste0(label, "-", n)
    }
    used <- c(used, current)
  }
  used
}
headings <- content[prose & grepl("^#{1,6}[[:space:]]+.", text),
                    .(document, line, title = sub("^#{1,6}[[:space:]]+", "", text))]
headings[, id := number_occurrences(heading_id(title)), by = document]
fwrite(headings[, .(document, line, id)], file.path(dest, "headings.tsv"), sep = "\t")

# 3. Retain the exact requested target. Only a target inside the known
# documents can have its heading verified here. External URLs are counted
# once each without requesting any content.
local <- references[prose & !external, .(document, line, target)]
link <- utils::URLdecode(local$target)
paths <- sub("#.*", "", link)
anchor <- ifelse(grepl("#", link, fixed = TRUE), sub("^[^#]*#", "", link), "")
paths[paths == ""] <- basename(local$document[paths == ""])
full <- file.path(original, dirname(local$document), paths)
resolved <- normalizePath(full, mustWork = FALSE)
doc <- match(resolved, normalizePath(file.path(original, docs)))
ids <- paste(docs[doc], anchor, sep = "#")
known <- paste(headings$document, headings$id, sep = "#")
local[, check := fcase(!file.exists(full), "missing", !nzchar(anchor), "path",
                       is.na(doc), "other_document", ids %in% known, "anchor",
                       default = "unconfirmed_heading")]
issues <- local[check %in% c("missing", "unconfirmed_heading")]
summary <- data.table(documents = length(docs), initial = nrow(flat), absent = nrow(missing),
                      checked = nrow(local), issues = nrow(issues),
                      external = uniqueN(references[prose & external, target]))
print(summary)
print(local[, .N, by = check])
if (nrow(issues)) print(head(issues))
fwrite(local, file.path(dest, "document_links.tsv"), sep = "\t")
fwrite(issues, file.path(dest, "links_for_review.tsv"), sep = "\t")
fwrite(summary, file.path(dest, "totals.tsv"), sep = "\t")
cat("Saved original document checks in", dest, "\n")
