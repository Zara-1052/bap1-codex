# 29_reagents/public_records.R
# One row per saved record. Only a fingerprint of the derived reading
# text enters the results here. The full articles stay on the source host.
article_fields <- function(path) {
  item <- jsonlite::read_json(path)
  paper_id <- tools::file_path_sans_ext(basename(path))
  columns <- c("id", "pmcid", "doi", "authorString", "title", "pubYear",
               "firstPublicationDate", "isOpenAccess")
  row <- as.data.table(as.list(vapply(columns, function(f)
    if (is.null(item[[f]])) NA_character_ else item[[f]], "")))
  row[, journal := if (is.null(item$journalInfo$journal$title)) NA_character_
                    else item$journalInfo$journal$title]
  expected <- if (is.na(row$pmcid)) paste0("pmid", row$id) else row$pmcid
  if (expected != paper_id) stop("Identifier mismatch in ", path)
  row[, c("record", "database", "sha256") := list(paper_id, item$source,
                                                  digest::digest(file = path, algo = "sha256"))]
  row
}

# A deposited XML file counts as a reading copy only when the article
# actually has a body element. Collapse runs of Unicode whitespace
# *within* each selected element, preserving the order and nested text.
article_body <- function(path) {
  xml <- xml2::read_xml(path, options = "NONET")
  body <- xml2::xml_find_first(xml, "/article/body")
  if (inherits(body, "xml_missing")) return(NULL)
  nodes <- xml2::xml_find_all(body, ".//title|.//p|.//label")
  lines <- gsub("(*UCP)\\s+", " ", xml2::xml_text(nodes), perl = TRUE)
  paste(lines, collapse = "\n")
}

# For a requested PMCID the original retrieval examined the versioned
# archive keys and chose the largest directory version. A .source receipt
# normally preserves only that key, so the full listing remains unknown.
selected_key <- function(pmc, keys) {
  pattern <- paste0("^", pmc, "[.]([0-9]+)/", pmc, "[.]([0-9]+)[.]xml$")
  eligible <- keys[grepl(pattern, keys)]
  if (!length(eligible)) return(NA_character_)
  version <- as.integer(sub(pattern, "\\1", eligible))
  tail(eligible[order(version)], 1)
}

reading_record <- function(folder, pmc) {
  path <- file.path(folder, paste0(pmc, ".xml"))
  receipt <- file.path(folder, paste0(pmc, ".source"))
  base <- "https://pmc-oa-opendata.s3.amazonaws.com/"
  keys <- if (file.exists(receipt)) substring(readLines(receipt, warn = FALSE), nchar(base) + 1)
  else character()
  key <- selected_key(pmc, keys)
  link <- if (is.na(key)) NA_character_ else paste0(base, key)
  if (file.exists(receipt) && (is.na(key) || link != readLines(receipt, warn = FALSE)))
    stop("Inspect source receipt ", receipt)
  text <- if (file.exists(path)) article_body(path) else NULL
  fingerprint <- if (!is.null(text)) digest::digest(charToRaw(enc2utf8(text)), algo = "sha256",
                                                   serialize = FALSE) else NA_character_
  data.table(record = pmc, copy_source = link, xml = file.exists(path), body = !is.null(text),
             derived_bytes = if (is.null(text)) 0L else nchar(text, type = "bytes"),
             derived_sha256 = fingerprint)
}
