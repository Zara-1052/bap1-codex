# 94_claims/review_records.R
# The archived programs contain written judgments and source quotations.
# Use the standard Python parser to read their syntax without executing
# the files. Only literal fields, named text constants and addition of
# two strings are accepted. The analysis of these records is in R.
source("shared/formats.R")
read_records <- function(path) {
  ast <- reticulate::import("ast", convert = FALSE)
  json <- reticulate::import("json", convert = FALSE)
  text <- paste(readLines(path, encoding = "UTF-8"), collapse = "\n")
  tree <- ast$parse(text)
  attributes <- reticulate::py_eval("lambda n: dict(tag=type(n).__name__, **vars(n))", convert = FALSE)
  encoded <- reticulate::py_to_r(json$dumps(tree, default = attributes))
  jsonlite::fromJSON(encoded, simplifyVector = FALSE)$body
}
# Decode a value, retaining empty text and distinguishing absent (None)
# replacements from instructions to remove a sentence.
record_value <- function(node, constants = list()) {
  kind <- node$tag
  if (kind == "Constant") {
    if (is.null(node$value)) return(NA_character_)
    return(node$value)
  }
  if (kind == "Name" && node$id %in% names(constants)) return(constants[[node$id]])
  if (kind == "BinOp" && node$op$tag == "Add") {
    a <- record_value(node$left, constants)
    b <- record_value(node$right, constants)
    stopifnot(is.character(a), is.character(b))
    return(paste0(a, b))
  }
  if (kind %in% c("Tuple", "List")) return(lapply(node$elts, record_value, constants = constants))
  if (kind == "Call" && identical(node$func$id, "dict") && !length(node$args)) {
    fields <- lapply(node$keywords, function(x) record_value(x$value, constants))
    return(setNames(fields, vapply(node$keywords, "[[", "", "arg")))
  }
  print(node)
  stop("Unexpected syntax at ", node$lineno, ". Inspect the new record before use.")
}
assigned_record <- function(program, name) {
  rows <- Filter(function(x) x$tag == "Assign" && identical(x$targets[[1]]$id, name), program)
  if (length(rows) != 1L) stop("Expected one assignment to ", name)
  rows[[1]]$value
}
