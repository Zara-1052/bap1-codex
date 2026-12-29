# 29_reagents/section_29rg07_review_sources.R
# What did the mechanism review actually cite, and from which reading source?
# Unit    one DOI in the review text or its two additional figure references
# Inputs  29rg04 reading lists, 29rg06 title lists and the three mechanism review notes
# Outputs ranked duplicate records, reading routes and crosswalk to the archived topic searches
# From research/R in mariner_env run
# Rscript 29_reagents/section_29rg07_review_sources.R

library(data.table)
setDTthreads(1L)
out <- "29_reagents/tables"
review <- "../reviews/synthesis_mechanism"
notes <- list.files(review, pattern = "[.]md$", full.names = TRUE)
reading <- fread(file.path(out, "reading_lists.tsv"), na.strings = "NA", colClasses = "character")
screen <- fread(file.path(out, "mechanism_titles.tsv"), na.strings = "NA")

# 1. Trace citations back to the original prose, preserving capitalization
# in displayed DOIs. Add the two figure-level checks recorded separately.
links <- rbindlist(lapply(notes, function(note) {
  text <- paste(readLines(note), collapse = "\n")
  urls <- regmatches(text, gregexpr("https://doi.org/[^)]+", text))[[1]]
  if (length(urls)) data.table(note = basename(note), doi = sub("^https://doi.org/", "", urls))
}))
figures <- data.table(note = "figure check", doi = c("10.1038/ng.3272", "10.1038/s41556-025-01805-8"))
links <- rbind(links, figures)
cited <- unique(links[, .(doi)])
cited[, doi_key := tolower(doi)]
print(links[, .(appearances = .N, articles = uniqueN(doi)), by = note])
fwrite(links, file.path(out, "review_mentions.tsv"), sep = "\t")

# 2. The reviewer gave precedence to the review sets, then the shared
# sets, then paper_followup. Skip the early list without a source field.
# On a duplicate retain the first available archive source, or the last
# metadata record if no reading copy is available.
choices <- reading[collection == "review" | (collection == "shared" & set != "core") |
                   set == "paper_followup"]
choices[, c("tier", "doi_key", "position") := list(match(collection, c("review", "shared", "polycomb")),
                                             tolower(doi), as.integer(position))]
setorder(choices, tier, set, position)
choices[, picked := {
  full <- which(!is.na(copy_source))
  seq_len(.N) == if (length(full)) full[1] else .N
}, by = doi_key]
choices[, cited_here := doi_key %in% cited$doi_key]
print(choices[doi_key == "10.64898/2026.05.05.722847", .(requested, id, pmcid, reading_copy, picked)])
fwrite(choices, file.path(out, "review_candidates.tsv"), sep = "\t", na = "NA")
lookup <- choices[picked == TRUE, !"doi"]
used <- merge(cited, lookup, by = "doi_key", all.x = TRUE)
if (anyNA(used$id)) {
  print(used[is.na(id), .(doi)])
  stop("Unresolved citations")
}

# 3. These manually described reading routes supersede archive links.
# Preserve figure-only and selected text evidence as such. An assigned
# link cannot independently establish what a reviewer read.
special <- data.table(
  doi_key = c("10.1038/ng.3272", "10.1038/s41556-025-01805-8", "10.1016/j.jgg.2024.10.012",
          "10.1073/pnas.1708044114", "10.1074/jbc.m113.475996"),
  scope = c("abstract, figures and captions, especially Fig. 7",
            "abstract, Figs. 7, 8 and Extended Data 10 with captions",
            "author PDF via web search, selected results and discussion",
            rep("PMC HTML, selected results and methods", 2)),
  route = c("https://www.nature.com/articles/ng.3272/figures/7",
            "https://www.nature.com/articles/s41556-025-01805-8/figures/8",
            "https://lulab.genetics.ac.cn/publications/2025/202411/P020250117403708479468.pdf",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC5604027/",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC3829398/"))
used[, c("reviewed", "access_url") := list("selected results and/or methods in PMC article", copy_source)]
used[special, on = "doi_key", c("reviewed", "access_url") := list(i.scope, i.route)]
if (anyNA(used$access_url)) {
  print(used[is.na(access_url)])
  stop("Check reading route")
}

# 4. Clean citation display names by decoding the entities in the
# retained titles, then stripping markup. Use the indexed publication
# year, which may differ from the issue year and first online date.
plain_title <- function(x) {
  x <- gsub("&lt;", "<", x, fixed = TRUE)
  x <- gsub("&gt;", ">", x, fixed = TRUE)
  x <- gsub("&amp;", "&", x, fixed = TRUE)
  gsub("<[^>]+>", "", x)
}
records <- used[, .(first_author = sub(",.*", "", authorString), publication_year = pubYear,
                   first_online = firstPublicationDate, journal, title = plain_title(title),
                   doi, pmid = id, pmcid,
                   format = fifelse(grepl("bioRxiv", journal, fixed = TRUE), "preprint", "journal"),
                   reviewed, access_url)]
setorderv(records, names(records))
fwrite(records, file.path(out, "review_sources.tsv"), sep = "\t", na = "NA")
print(records[, .N, by = .(reviewed, format)])

# 5. Locate reviewed papers in these six topic searches where possible.
# Some came through other searches or existing papers. This is a tracing
# aid, not a measure of recall for the wider scientific literature.
used[, hit := doi_key %in% tolower(screen$doi)]
fwrite(used[, .(doi, id, set, collection, hit)], file.path(out, "citations_in_search.tsv"), sep = "\t")
cat(nrow(records), "citations,", sum(used$hit), "listed by DOI in the six screens. Saved in", out, "\n")
