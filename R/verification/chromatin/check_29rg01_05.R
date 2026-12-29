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

# 1. Query response bytes, explicit order, fields and missing values.
broad <- fresh("assay_candidates")
focus <- fresh("specific_titles")
queries <- fresh("antibody_queries")
broad_log <- readLines(file.path(logs, "epitope_literature.log"))
focus_log <- readLines(file.path(logs, "epitope_titles.log"))
for (i in seq_len(nrow(queries))) {
  label <- queries$query[i]
  trail <- if (i <= 4) broad_log else focus_log
  call <- grep("^https://.*[?]query=", trail, value = TRUE)[if (i <= 4) i else i - 4]
  query <- utils::URLdecode(gsub("+", " ", sub("&pageSize=.*", "", sub(".*[?]query=", "", call)), fixed = TRUE))
  stopifnot(identical(query, queries$text[i]), any(grepl(queries$sha256[i], trail, fixed = TRUE)),
            grepl("pageSize=100&format=json&resultType=lite", call, fixed = TRUE))
  if (i <= 4) stopifnot(paste(label, queries$total[i], queries$shown[i], queries$sha256[i]) %in% trail)
}
full <- read_text_table(file.path(reference, "epitope_sources.tsv"))
fields <- names(full)
compare_tables("29rg01broad", broad[, ..fields], full, c("query", "id"))
stopifnot(identical(broad$id, full$id))
later <- read_text_table(file.path(reference, "epitope_focused.tsv"))
compare_tables("29rg01focused", focus, later, c("search", "id"))
stopifnot(identical(focus$id, later$id))
# Flatten spacing in the two console displays of (pmcid, DOI, title).
printed <- function(x, log) {
  h <- grep("^ +pmcid +doi +title *$", log)
  if (length(h) != 1) stop("Inspect header")
  actual <- trimws(gsub(" +", " ", log[h + seq_len(nrow(x))]))
  expected <- x[, paste(ifelse(is.na(pmcid), "None", pmcid), ifelse(is.na(doi), "None", doi), title)]
  bad <- actual != gsub(" +", " ", expected)
  if (any(bad)) {
    print(head(data.table(actual, expected)[bad]))
    stop("Displayed records")
  }
  stopifnot(startsWith(log[h + nrow(x) + 1], "exit 0 at "))
  cat(nrow(x), "displayed records match in order\n")
}
printed(fresh("title_preview"), broad_log)
printed(focus, focus_log)

# 2. Check all assignments and exclusions. Core versus later source versions
# are preserved by SHA-256 in the main collection. The review helper is a copy.
q <- fresh("requested_sources")
for (label in unique(q[collection == "shared", log])) {
  lines <- readLines(file.path("../logs", paste0(label, ".log")))
  file <- if (label == "lit_core") "../code/history/get_papers_epmc.py" else "../literature/get_papers.py"
  stopifnot(startsWith(lines[4], sha(file)))
}
stopifnot(sha(file.path(review, "get_papers.py")) == sha("../literature/get_papers.py"))
a <- fresh("reading_lists")
all_chosen <- fresh("resolved_candidates")
excluded <- all_chosen[included == "FALSE"]
stopifnot(nrow(excluded) == 1L, excluded$requested == "10.1038/nature13199",
          any(grepl("10.1038/nature13199", readLines("../literature/acquisition.md"), fixed = TRUE)))
receipts <- list()
for (group in unique(q$collection)) {
  jobs <- q[collection == group]
  for (s in unique(jobs$set)) {
    batch <- jobs[set == s]
    file <- file.path(directories[group], paste0(s, ".tsv"))
    good <- batch[is.na(issue)]
    row <- a[set == s & collection == group]
    if (!nrow(good)) {
      stopifnot(!file.exists(file), !nrow(row))
    } else {
      previous <- read_text_table(file)
      fields <- names(previous)
      compare_tables(paste0("29rg04_", s), row[, ..fields], previous, "requested")
      if (group != "review") stopifnot(identical(row$requested, previous$requested))
    }
    folder <- c(shared = "../logs", polycomb = logs, review = review)[group]
    text <- readLines(file.path(folder, paste0(batch$log[1], ".log")))
    success <- all_chosen[collection == group & set == s]
    if (nrow(success))
      stopifnot(all(success[, paste(requested, record, reading_copy)] %in% text))
    if (nrow(good) < nrow(batch))
      stopifnot(paste0("RuntimeError: ", nrow(good), "/", nrow(batch), " papers retrieved") %in% text)
    if (group != "review")
      stopifnot(startsWith(tail(text, 1), if (nrow(good) < nrow(batch)) "exit 1 at " else "exit 0 at "))
    receipts[[s]] <- data.table(collection = group, set = s, requests = nrow(batch),
                                successful = nrow(good), retained = nrow(row), order_checked = group != "review")
  }
}
batches <- rbindlist(receipts)
fwrite(batches, "verification/chromatin/fields/29rg04_receipts.tsv", sep = "\t")
print(batches[, .(calls = .N, requests = sum(requests), successes = sum(successful),
                  retained = sum(retained)), by = collection])

# 3. Compare each extracted reading copy byte-for-byte by digest. The
# derived text is never saved inside the R project.
folders <- c(polycomb = file.path(retained, "downloads/literature"),
             shared = file.path(work, "downloads/literature"),
             review = file.path(review, "downloads/literature"))
index <- new("indexed_records.tsv")
files <- file.path(folders[index$collection], paste0(index$record, ".txt"))
stopifnot(identical(unname(file.exists(files)), index$body))
text_hash <- data.table(collection = index$collection, record = index$record,
                        derived_bytes = as.integer(file.size(files)), derived_sha256 = NA_character_)
text_hash[is.na(derived_bytes), derived_bytes := 0L]
text_hash[index$body, derived_sha256 := vapply(files[index$body], sha, "")]
fields <- names(text_hash)
compare_tables("29rg03text", index[, ..fields], text_hash, c("collection", "record"))
cat(sum(index$body), "retained copies,", sum(index$derived_bytes), "bytes\n")
print(index[, .(IDs = uniqueN(id), bodies = sum(body)), by = collection])

# 4. Two original failed requests and a separately exercised scan.
attempts <- new("direct_attempts.tsv")
stopifnot(identical(attempts$http, c(403L, 500L, rep(NA_integer_, 4))),
          !file.exists(file.path(retained, "downloads/literature/AM61101_dot.jpg")),
          !length(list.files(file.path(retained, "epitope"), pattern = "[.]xml$")))
coverage <- fresh("article_coverage")
scan <- read_text_table("verification/chromatin/fields/29rg_xml_articles.tsv")
fields <- names(scan)
compare_tables("29rg05articles", coverage[!is.na(matches), ..fields], scan, "pmcid")
compare_tables("29rg05blocks", fresh("screen_indices"),
               read_text_table("verification/chromatin/fields/29rg_xml_blocks.tsv"),
               c("pmcid", "kind", "index"))
cat("The original endpoint failed before screening. Independent XML check uses the separate PMC files.\n")
print(sessionInfo())
