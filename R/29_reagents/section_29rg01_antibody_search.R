# 29_reagents/section_29rg01_antibody_search.R
# Were calibration and neighboring-mark effects sought for both H3K36 and H3K27?
# Unit    one search, then one returned bibliographic record per search
# Inputs  eight saved Europe PMC pages in retained/polycomb/epitope
# Outputs the queries, complete title lists, eligibility flags and displayed short lists
# From research/R in mariner_env run
# Rscript 29_reagents/section_29rg01_antibody_search.R

library(data.table)
setDTthreads(1L)
work <- Sys.getenv("BAP1_WORK", "/data2/codex/work")
polycomb <- file.path(work, "retained/polycomb")
out <- "29_reagents/tables"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
source("29_reagents/search_results.R")
archive <- file.path(polycomb, "epitope")
broad <- c("same_target", "neighbor", "reagent", "calibration")
focused <- paste0("specific", 1:4)
search_names <- c(broad, focused)

# 1. Start with the two marks on the same histone tail. An antibody
# recognizing one mark less well in the presence of the other could
# produce an apparent exclusion even if both are physically present.
example <- search_page(file.path(archive, "same_target.json"), "same_target")
print(example$search[, .(text, total, shown)])
print(head(example$titles[, .(id, pmcid, title)], 2))

# 2. The 39255 query addresses the H3K36me2 product. The calibration
# query is deliberately broader. Only the first 100 hits were requested
# per search. Check whether this truncates any list before pooling.
pages <- lapply(search_names, function(name) search_page(file.path(archive, paste0(name, ".json")), name))
queries <- rbindlist(lapply(pages, "[[", "search"))
print(queries[, .(query, type, total, shown, page_size)])
if (any(queries$shown < queries$total)) print(queries[shown < total])
all_titles <- rbindlist(lapply(pages, "[[", "titles"))
fwrite(queries, file.path(out, "antibody_queries.tsv"), sep = "\t")

# 3. A paper may belong to several searches. Preserve these duplicates
# before filtering the title and showing only the first hit for each ID.
candidates <- all_titles[query %in% broad]
candidates[, title_matches := !is.na(title) &
             grepl("antibod|Specificity|quantitative ChIP|ICeChIP|specificity of",
                   title, ignore.case = TRUE)]
candidates[, first_match := title_matches & cumsum(title_matches) == 1L, by = id]
preview <- head(candidates[first_match == TRUE], 28)
print(candidates[duplicated(id) | duplicated(id, fromLast = TRUE), .(id, query, title_matches)])
fwrite(candidates, file.path(out, "assay_candidates.tsv"), sep = "\t", na = "NA")
fwrite(preview, file.path(out, "title_preview.tsv"), sep = "\t", na = "NA")

# 4. A separate set of title and abstract queries kept the first occurrence
# of each ID without applying the display filter above. Preserve the first
# query number, even when a preceding query retrieved no titles.
specific <- all_titles[query %in% focused]
specific[, search := match(query, focused)]
specific[, first := !duplicated(id)]
specific_screen <- specific[first == TRUE, .(search, id, pmcid, doi, title, pubYear, isOpenAccess)]
fwrite(specific, file.path(out, "specific_candidates.tsv"), sep = "\t", na = "NA")
fwrite(specific_screen, file.path(out, "specific_titles.tsv"), sep = "\t", na = "NA")
print(head(specific_screen[, .(pmcid, doi, title)], 25))
cat(nrow(candidates), "broad hits,", uniqueN(candidates$id), "IDs,",
    nrow(preview), "displayed. Focused screen retained", nrow(specific_screen), "IDs in", out, "\n")
