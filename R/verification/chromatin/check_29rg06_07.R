source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
out <- "29_reagents/tables"
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
review <- file.path(work, "scratch/synthesis_mechanism")
directories <- c(polycomb = reference, shared = "../literature", review = review)
logs <- "../investigations/polycomb/logs"
read_text_table <- function(path, header = TRUE) {
  as.data.table(read.delim(path, header = header, colClasses = "character",
                           check.names = FALSE, na.strings = c("NA", ""), quote = "\"",
                           fileEncoding = "UTF-8"))
}
fresh <- function(name) read_text_table(file.path(out, paste0(name, ".tsv")))
sha <- function(path) digest::digest(file = path, algo = "sha256")

items <- fresh("mechanism_titles")
for (topic in unique(items$query)) {
  ref <- read_text_table(file.path(review, paste0(topic, ".tsv")), header = FALSE)
  setnames(ref, c("id", "doi", "title"))
  selected <- items[query == topic, .(id, doi, title)]
  compare_tables(paste0("29rg06_", topic), selected, ref, "id")
  stopifnot(identical(selected$id, ref$id))
}
records <- fresh("review_sources")
review_dir <- "../reviews/synthesis_mechanism"
previous <- read_text_table(file.path(review_dir, "sources.tsv"))
compare_tables("29rg07sources", records, previous, "doi")
stopifnot(identical(records$doi, previous$doi), nrow(records) == 38L)
status <- fresh("citations_in_search")
stopifnot(!anyDuplicated(status$doi))
print(status[, .N, by = .(hit, collection)])

# Keep the historical link check local. It tested targets and whether
# the requested section string occurred on the corresponding page.
for (doc in list.files(review_dir, "[.]md$", full.names = TRUE)) {
  txt <- paste(readLines(doc), collapse = "\n")
  links <- regmatches(txt, gregexpr("[]][(][^)]+[)]", txt))[[1]]
  target <- sub("[)]$", "", sub("^[]][(]", "", links))
  target <- target[!startsWith(target, "https://")]
  for (link in target) {
    p <- strsplit(link, "#", fixed = TRUE)[[1]]
    file <- file.path(dirname(doc), p[1])
    if (!file.exists(file)) stop(link)
    if (length(p) > 1 && !any(grepl(gsub("-", " ", p[2]), tolower(readLines(file)), fixed = TRUE)))
      stop("Missing anchor ", link)
  }
  cat(length(target), "local links in", doc, "\n")
}
cat("Historical manual reading record SHA-256", sha(file.path(review, "reading_record.py")), "\n")
for (pkg in c("data.table", "jsonlite", "digest", "xml2"))
  cat(pkg, as.character(packageVersion(pkg)), "\n")
