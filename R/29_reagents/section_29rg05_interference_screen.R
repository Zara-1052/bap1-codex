# 29_reagents/section_29rg05_interference_screen.R
# Did the planned text screen establish specificity for the laboratory reagent?
# Unit    one requested source, then one paragraph or table in a retained article
# Inputs  two failed retrieval logs, antibody records from 29rg04, retained PMC article XML
# Outputs request outcomes, matched indices and article summaries without exporting article text
# From research/R in mariner_env run
# Rscript 29_reagents/section_29rg05_interference_screen.R

library(data.table)
setDTthreads(1L)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
polycomb <- file.path(work, "retained/polycomb")
out <- "29_reagents/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
library(xml2)
archive <- file.path(polycomb, "downloads/literature")
logs <- "../investigations/polycomb/logs"
articles <- fread(file.path(out, "antibody_reading.tsv"), na.strings = "NA")
product <- "https://www.activemotif.com/images/product_details/61101_4.jpg"
europe <- "https://www.ebi.ac.uk/europepmc/webservices/rest/"

# 1. The illustrative H3K36me3 product image request failed. Even an
# available demonstration would not establish calibration of this lot.
# The first of five XML requests also failed and stopped the direct run.
vendor <- readLines(file.path(logs, "product_control.log"))
direct <- readLines(file.path(logs, "epitope_text.log"))
stopifnot(product %in% vendor, any(startsWith(vendor, "exit 22 at ")),
          any(startsWith(direct, "exit 1 at ")))
vendor_http <- as.integer(sub(".*error: ", "", grep("^curl: ", vendor, value = TRUE)))
run <- grep("^run .*epitope_text[.]py get ", direct, value = TRUE)
pmcs <- strsplit(trimws(sub("^.* get ", "", run)), " +")[[1]]
urls <- paste0(europe, pmcs, "/fullTextXML")
requests <- data.table(target = c("61101", pmcs), url = c(product, urls))
first_response <- strsplit(grep(paste0("^", urls[1], " "), direct, value = TRUE), " ")[[1]]
requests[, http := c(vendor_http, as.integer(first_response[2]), rep(NA_integer_, length(pmcs) - 1L))]
requests[, status := fifelse(is.na(http), "not reached", "request failed")]
print(requests[, .(target, http, status)])
fwrite(requests, file.path(out, "direct_attempts.tsv"), sep = "\t", na = "NA")

# 2. A separate PMC archive supplied some XML. Apply the uncompleted
# screen here as an extension. Missing XML is distinct from an article
# with zero paragraphs containing the target strings. The test is case
# sensitive and searches each original paragraph independently.
articles[, original_group := pmcid %in% pmcs]
available <- articles[reading_copy == "PMC public full text"]
unavailable <- articles[reading_copy != "PMC public full text"]
print(unavailable[, .(id, pmcid, doi, original_group)])
test_paragraph <- function(s) {
  grepl("K36", s, fixed = TRUE) & grepl("antibod|specific|K27|recognition", s)
}
test_table <- function(s) grepl("K36|39255", s)
example <- read_xml(file.path(archive, paste0(pmcs[1], ".xml")), options = "NONET")
paragraphs <- xml_text(xml_find_all(example, ".//body//p"))
example_indices <- which(test_paragraph(paragraphs)) - 1L
print(example_indices)
# Inspect one match in memory with paragraphs[example_indices[1] + 1].

# 3. Preserve zero-based indices and the length of the printed preview
# without redistributing text. The historical display used 370 and 430
# characters for paragraphs and tables, respectively.
scan_article <- function(pmc) {
  path <- file.path(archive, paste0(pmc, ".xml"))
  xml <- read_xml(path, options = "NONET")
  meta <- xml_find_first(xml, ".//article-meta")
  paragraphs <- xml_text(xml_find_all(xml, ".//body//p"))
  tables <- xml_text(xml_find_all(xml, ".//table"))
  p <- test_paragraph(paragraphs)
  t <- test_table(tables)
  blocks <- data.table(pmcid = pmc, kind = rep(c("paragraph", "table"), c(length(p), length(t))),
                       index = c(seq_along(p), seq_along(t)) - 1L, match = c(p, t),
                       characters = nchar(c(paragraphs, tables)))
  blocks[, shown := fifelse(match, pmin(characters, fifelse(kind == "paragraph", 370L, 430L)), 0L)]
  summary <- data.table(pmcid = pmc, sha256 = digest::digest(file = path, algo = "sha256"),
                        article_title = xml_text(xml_find_first(meta, ".//article-title")),
                        article_doi = xml_text(xml_find_first(meta, "article-id[@pub-id-type='doi']")),
                        paragraphs = length(p), matches = sum(p), tables = length(t), table_matches = sum(t))
  list(summary = summary, blocks = blocks)
}
screened <- lapply(available$pmcid, scan_article)
blocks <- rbindlist(lapply(screened, "[[", "blocks"))
summary <- rbindlist(lapply(screened, "[[", "summary"))
coverage <- merge(articles, summary, by = "pmcid", all.x = TRUE, sort = FALSE)
if (any(tolower(coverage$article_doi) != tolower(coverage$doi), na.rm = TRUE)) {
  print(coverage[tolower(article_doi) != tolower(doi), .(pmcid, doi, article_doi)])
  stop("Check XML identity")
}
print(coverage[, .(pmcid, original_group, paragraphs, matches, tables, table_matches)])
fwrite(blocks, file.path(out, "screen_indices.tsv"), sep = "\t")
fwrite(coverage, file.path(out, "article_coverage.tsv"), sep = "\t", na = "NA")
cat("Passage indices saved in", out, ". The original direct XML screen produced no passages.\n")
