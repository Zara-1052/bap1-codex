# 94_claims/archive.R
# Read-only access to versions within the original research Git directory.
# The later archive import changed commit IDs. Translate the IDs using the
# recorded mapping instead of substituting a file with a similar timestamp.
research_root <- normalizePath("..")
commit_map <- read.table(file.path(research_root, ".git/filter-repo/commit-map"),
                         header = TRUE, colClasses = "character")
original_version <- function(prefix) {
  match <- commit_map[startsWith(commit_map$old, prefix), ]
  if (nrow(match) != 1L) stop("No unique version for ", prefix)
  match$new
}
git_read <- function(args, destination = TRUE) {
  arguments <- c("--no-optional-locks", "-c", "gc.auto=0", "-C", research_root, args)
  value <- system2("git", vapply(arguments, shQuote, character(1)), stdout = destination,
                   env = "GIT_NO_LAZY_FETCH=1")
  status <- if (isTRUE(destination)) attr(value, "status") else value
  if (!is.null(status) && status != 0L) stop("Unable to read ", paste(args, collapse = " "))
  value
}
# git cat-file emits the original bytes. Temporary decoding copies never
# replace an analysis input in the research tree.
archive_copy <- function(prefix, path) {
  location <- tempfile(pattern = "review_", fileext = if (endsWith(path, ".gz")) ".gz" else ".txt")
  object <- paste0(original_version(prefix), ":", path)
  git_read(c("cat-file", "blob", object), destination = location)
  location
}
archive_lines <- function(prefix, path) {
  readLines(archive_copy(prefix, path), encoding = "UTF-8", warn = FALSE)
}
archive_table <- function(prefix, path, ...) {
  read.delim(archive_copy(prefix, path), check.names = FALSE, stringsAsFactors = FALSE, ...)
}
# Preserve visual precision and missing values in statement and evidence
# tables. Tabs within the historical text fields are quoted for TSV readers.
write_review <- function(data, path, ending = "\n") {
  data.table::fwrite(data, path, sep = "\t", na = "", quote = "auto", eol = ending, nThread = 1L)
}
