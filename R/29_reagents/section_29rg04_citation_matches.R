# 29_reagents/section_29rg04_citation_matches.R
# Which record did each request identify, and which remained usable?
# Unit    one attempted publication identifier within a request set
# Inputs  29rg02 request histories, 29rg03 retained records and the receipt for the ambiguous DOI
# Outputs all candidate identities, resolved records, explicit exclusions and antibody reading list
# From research/R in mariner_env run
# Rscript 29_reagents/section_29rg04_citation_matches.R

library(data.table)
setDTthreads(1L)
out <- "29_reagents/tables"
requests <- fread(file.path(out, "requested_sources.tsv"), na.strings = "NA")
catalog <- fread(file.path(out, "indexed_records.tsv"), na.strings = "NA", colClasses = "character")
followup <- "../investigations/polycomb/logs/papers_ids.log"
unrelated <- "10.1038/nature13199"   # original exclusion in literature/acquisition.md

# 1. Each record can be indexed by several kinds of identifier. Numeric
# identifiers select MED only. Keep the two appearances of the Laas DOI
# separate. One request named the DOI, a second supplied a MED identifier.
keys <- rbindlist(list(
  catalog[!is.na(pmcid), .(collection, key = pmcid, record)],
  catalog[database == "MED", .(collection, key = id, record)],
  catalog[!is.na(doi), .(collection, key = tolower(doi), record)]))
requests[, key := fifelse(startsWith(requested, "10."), tolower(requested), requested)]
candidates <- merge(requests, keys, by = c("collection", "key"), all.x = TRUE, sort = FALSE,
                    allow.cartesian = TRUE)
candidates[, matches := sum(!is.na(record)), by = .(collection, set, position)]
print(candidates[matches != 1, .(collection, set, requested, issue, matches, record)])

# 2. The saved response filename in the log localizes the duplicate DOI.
# No complete remote result lists were kept for these core queries.
# Failed lookups remain failed even if a later identifier found that work.
candidates[, chosen := is.na(issue) & matches == 1]
ambiguous <- candidates[is.na(issue) & matches > 1]
print(ambiguous[, .(set, requested, record)])
receipt <- readLines(followup)
candidates[set == "paper_followup" & matches > 1,
           chosen := paste(requested, record) %in% sub(" (PMC public full text|metadata only)$", "", receipt)]
exceptions <- candidates[, .(expected = sum(is.na(issue)) > 0, selected = sum(chosen)),
                         by = .(collection, set, requested)][selected != as.integer(expected)]
if (nrow(exceptions)) {
  print(exceptions)
  stop("Check lookup identity")
}
fwrite(candidates, file.path(out, "candidate_identities.tsv"), sep = "\t", na = "NA")

# 3. Restore the earlier Europe PMC condition for the initial run. Only
# open articles were considered for XML then. Every such request failed,
# so the remaining records showed metadata even when PMC later had XML.
selected <- merge(candidates[chosen == TRUE], catalog, by = c("collection", "record"),
                  all.x = TRUE, sort = FALSE)
setorder(selected, collection, set, position)
print(selected[set == "core", .(requested, isOpenAccess, reading_copy)])
if (nrow(selected[set == "core" & isOpenAccess == "Y"])) stop("Inspect early XML receipts")
selected[set == "core", c("copy_source", "reading_copy") := list(NA_character_, "metadata only")]
selected[, included := !(set == "promoters" & requested == unrelated)]
print(selected[included == FALSE, .(requested, title)])
fwrite(selected, file.path(out, "resolved_candidates.tsv"), sep = "\t", na = "NA")
retained <- selected[included == TRUE,
                     .(collection, set, position, requested, id, pmcid, doi, authorString,
                       title, pubYear, firstPublicationDate, isOpenAccess, journal, reading_copy, copy_source)]
fwrite(retained, file.path(out, "reading_lists.tsv"), sep = "\t", na = "NA")
print(retained[, .(requests = .N, unique_ids = uniqueN(id),
                   full_text = sum(reading_copy == "PMC public full text")), by = collection])

# 4. The set of specific articles obtained for technical reading can now
# be compared with the earlier searches. A candidate missed by both lists
# may still have been requested directly. This is a coverage diagnostic.
broad <- fread(file.path(out, "assay_candidates.tsv"), na.strings = "NA")
narrow <- fread(file.path(out, "specific_titles.tsv"), na.strings = "NA")
antibodies <- retained[set == "epitope_records"]
antibodies[, c("broad_hit", "narrow_hit") := list(id %in% broad$id, id %in% narrow$id)]
print(antibodies[, .(pmcid, requested, id, broad_hit, narrow_hit, reading_copy)])
fwrite(antibodies, file.path(out, "antibody_reading.tsv"), sep = "\t", na = "NA")
cat("Candidate, reading and antibody lists saved in", out, "\n")
