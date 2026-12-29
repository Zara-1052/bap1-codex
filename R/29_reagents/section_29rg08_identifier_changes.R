# 29_reagents/section_29rg08_identifier_changes.R
# Did two mistaken DOI requests remove an intended paper from the evidence?
# Unit    one original request and its documented intended identifier
# Inputs  29rg02 attempts, 29rg04 candidate identities and 29rg07 cited records
# Outputs specific DOI outcomes and source-set sizes before and after review
# From research/R in mariner_env run
# Rscript 29_reagents/section_29rg08_identifier_changes.R

library(data.table)
setDTthreads(1L)
out <- "29_reagents/tables"
questions <- fread(file.path(out, "requested_sources.tsv"), na.strings = "NA")
results <- fread(file.path(out, "resolved_candidates.tsv"), na.strings = "NA")
articles <- fread(file.path(out, "review_sources.tsv"), na.strings = "NA")
history <- data.table(
  set = c("promoters", "promoters", "newlinks", "newlinks"),
  goal = rep(c("CAGE promoters", "DNA methylation valleys"), each = 2L),
  intended = rep(c(FALSE, TRUE), 2L),
  requested = c("10.1038/nature13199", "10.1038/nature13182",
                "10.1038/s13059-018-1390-8", "10.1186/s13059-018-1390-8"))

# 1. The CAGE source was included alongside the unrelated paper in
# the same request set. The incorrect valley DOI yielded zero matches.
# The corrected DOI was in that set too, and the same study was already
# indexed by PMCID in the reciprocal literature list.
pairs <- merge(history, questions[, .(set, requested, issue)], by = c("set", "requested"),
               all.x = TRUE, sort = FALSE)
pairs <- merge(pairs, results[, .(set, requested, pmcid, doi, title, included)],
               by = c("set", "requested"), all.x = TRUE, sort = FALSE)
pairs[, other_sets_with_doi := vapply(seq_len(.N), function(i) {
  if (is.na(doi[i])) return(NA_integer_)
  uniqueN(results$set[results$doi == doi[i] & results$set != set[i] & results$included])
}, integer(1))]
pairs[, cited_in_mechanism := !is.na(doi) & tolower(doi) %in% tolower(articles$doi)]
print(pairs[, .(goal, intended, requested, pmcid, issue, title)])
fwrite(pairs, file.path(out, "identifier_changes.tsv"), sep = "\t", na = "NA")

# 2. Compare all successful queries to the actual retained sets. The
# wrong prefix affects failed requests, whereas an unrelated successful
# lookup changes the number of available records unless excluded.
sizes <- results[set %in% history$set,
                 .(retrieved = .N, retained = sum(included), removed = sum(!included)), by = set]
sizes <- merge(sizes, questions[set %in% history$set,
                                .(queries = .N, lookup_failures = sum(!is.na(issue))), by = set], by = "set")
print(sizes)
fwrite(sizes, file.path(out, "reviewed_sizes.tsv"), sep = "\t")
cat("Identifier effects saved in", out, "\n")
