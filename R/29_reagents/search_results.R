# 29_reagents/search_results.R
# Unpack one saved Europe PMC page in its returned order. Keep an empty
# search in the denominator even though it contributes no title rows.
search_page <- function(path, name) {
  raw <- jsonlite::read_json(path)
  records <- raw$resultList$result
  settings <- raw$request
  search <- data.table(query = name, text = settings$queryString, type = settings$resultType,
                       page_size = settings$pageSize, total = raw$hitCount, shown = length(records),
                       sha256 = digest::digest(file = path, algo = "sha256"))
  fields <- c("id", "pmcid", "doi", "title", "pubYear", "authorString", "isOpenAccess")
  title_rows <- rbindlist(lapply(records, function(x) {
    as.list(vapply(fields, function(f) if (is.null(x[[f]])) NA_character_ else x[[f]], ""))
  }))
  if (nrow(title_rows)) {
    title_rows[, c("query", "row_in_page") := list(name, .I)]
    setcolorder(title_rows, c("query", "row_in_page", fields))
  }
  list(search = search, titles = title_rows)
}
