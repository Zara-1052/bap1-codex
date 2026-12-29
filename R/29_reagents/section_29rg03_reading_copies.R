# 29_reagents/section_29rg03_reading_copies.R
# Which records have an article body available for technical reading?
# Unit    one retained database record within its original collection
# Inputs  core JSON, PMC XML and acquisition receipts from the three original collections
# Outputs bibliographic records with availability, link, version and text fingerprint
# From research/R in mariner_env run
# Rscript 29_reagents/section_29rg03_reading_copies.R

library(data.table)
setDTthreads(1L)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
polycomb <- file.path(work, "retained/polycomb")
out <- "29_reagents/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
review <- file.path(work, "scratch/synthesis_mechanism")
folders <- c(polycomb = file.path(polycomb, "downloads/literature"),
             shared = file.path(work, "downloads/literature"),
             review = file.path(review, "downloads/literature"))
source("29_reagents/public_records.R")

# 1. The first antibody candidate provides a concrete example. The
# isOpenAccess flag, availability of an archive copy, and presence of
# relevant passages in that copy are different questions.
example <- article_fields(file.path(folders["polycomb"], "PMC3019281.json"))
copy_status <- reading_record(folders["polycomb"], example$pmcid)
print(example[, .(pmcid, doi, title, isOpenAccess)])
print(copy_status[, .(xml, body, copy_source)])

# 2. Several databases can index the same work. Keep one row for each
# returned record in each collection before matching on any DOI. Full
# records were returned for the metadata query, unlike the earlier list
# of titles. The local filenames are PMCID, or pmid followed by record ID.
index_collection <- function(group) {
  folder <- folders[group]
  files <- list.files(folder, pattern = "[.]json$", full.names = TRUE)
  if (!length(files)) stop("Missing original collection ", folder)
  fields <- rbindlist(lapply(files, article_fields))
  status <- rbindlist(lapply(fields$record, function(p) reading_record(folder, p)))
  records <- merge(fields, status, by = "record", all = TRUE)
  if (anyDuplicated(records$record) || anyNA(records$id)) stop("Check IDs in ", folder)
  records[, collection := group]
  records[, reading_copy := fifelse(body, "PMC public full text", "metadata only")]
  records
}
catalog <- rbindlist(lapply(names(folders), index_collection))
print(catalog[, .(records = .N, xml = sum(xml), text = sum(body),
                  duplicate_DOIs = sum(duplicated(tolower(doi)))), by = collection])
print(catalog[, .N, by = .(collection, isOpenAccess, reading_copy)])
fwrite(catalog, file.path(out, "indexed_records.tsv"), sep = "\t", na = "NA")
cat(nrow(catalog), "records saved in", out, "\n")
