# 29_reagents/section_29rg06_mechanism_search.R
# Which archived searches contributed candidate papers on chromatin and DNA modification?
# Unit    one topic search and one returned item within it
# Inputs  six retained Europe PMC pages from the mechanism review
# Outputs query strings, article IDs and topics with repeat appearances retained
# From research/R in mariner_env run
# Rscript 29_reagents/section_29rg06_mechanism_search.R

library(data.table)
setDTthreads(1L)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
polycomb <- file.path(work, "retained/polycomb")
out <- "29_reagents/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
review <- file.path(work, "scratch/synthesis_mechanism")
source("29_reagents/search_results.R")
topics <- c("CREB", "CpG", "DNMT", "DNMT3A", "H3K36", "H3K4")

# 1. The short filenames are working labels. The archived request string
# is the definition to inspect. For example, CREB covers the neuronal and
# cerebellar methylation search, regardless of CREB binding.
pages <- lapply(topics, function(t) search_page(file.path(review, paste0(t, ".json")), t))
queries <- rbindlist(lapply(pages, "[[", "search"))
print(queries[, .(query, text, total, shown)])
if (any(queries$total != queries$shown)) print(queries[shown != total])

# 2. Keep missing DOI and repeated IDs. The review also used citation
# trails, previously retrieved articles and manual searches. Membership
# here does not define eligibility in the final reading record.
items <- rbindlist(lapply(pages, "[[", "titles"))
items[, topics_per_id := uniqueN(query), by = id]
print(items[, .(candidates = .N, missing_doi = sum(is.na(doi)),
                other_topic = sum(topics_per_id > 1)), by = query])
fwrite(queries, file.path(out, "mechanism_queries.tsv"), sep = "\t")
fwrite(items[, .(query, row_in_page, id, doi, title, topics_per_id)],
       file.path(out, "mechanism_titles.tsv"), sep = "\t", na = "NA")
cat(nrow(items), "title rows,", uniqueN(items$id), "distinct IDs. Saved in", out, "\n")
