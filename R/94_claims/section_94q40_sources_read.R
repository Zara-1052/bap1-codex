# 94_claims/section_94q40_sources_read.R
# How many distinct sources underlie the two historical literature counts?
# Unit    One named item, indexed by PubMed ID or its local source identifier
# Inputs  The earlier novelty note and 94n14 normalization reference table
# Outputs 94_claims/tables/records/ with source IDs, access categories and shared entries
# From research/R with the original Git objects run   Rscript 94_claims/section_94q40_sources_read.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/archive.R")
out <- "94_claims/tables/records"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
note <- archive_lines("37c62a1", "literature/opus_novelty.md")
review <- read.delim("94_scale_review/sources/reference_identity.tsv", colClasses = "character")
full <- read.delim(file.path(out, "full_text_papers.tsv"), colClasses = "character")

# 94q40.1  Each explicit identifier, including multiple items on one line
# The earlier note uses F for full text searched, A for abstract, S for
# snippet. One methods paper was viewed through a summary. The last
# source is an eScholarship record with no PubMed ID in the note.
pattern <- "PMID [0-9]+ \\[[^]]+\\]"
occurrences <- regmatches(note, gregexpr(pattern, note, perl = TRUE))
text <- unlist(occurrences)
indexed <- data.frame(line = rep(seq_along(note), lengths(occurrences)),
   pmid = sub("^PMID ([0-9]+).*", "\\1", text), label = sub("^.*\\[(.*)\\]$", "\\1", text)) %>%
   mutate(id = paste0("PMID ", pmid), access = if_else(label %in% c("A","F","S"), label, "summary"))
dissertation <- grep("eScholarship [a-z0-9]+", note)
stopifnot(length(dissertation) == 1L, grepl("[S]", note[dissertation], fixed = TRUE))
additional <- data.frame(line = dissertation, pmid = NA_character_,
     id = sub(".*(eScholarship [a-z0-9]+).*", "\\1", note[dissertation]), label = "S", access = "S")
first <- bind_rows(indexed, additional) %>% arrange(line)
stopifnot(!anyDuplicated(first$id), setequal(full$PMID, first$pmid[first$access == "F"]))
print(count(first, access))
write_review(first, file.path(out, "novelty_sources.tsv"))

# 94q40.2  Count overlap by identifier without matching on surname
# The two reading lists can include the same paper at different tiers.
# Do not match two missing IDs. A later paper without a PubMed ID stays
# in the source count with its own ID. “Opened” is a historical claim
# about access. These calculations count the recorded categories.
shared <- review %>% select(id, pmid, access_tier) %>%
    left_join(select(first, pmid, first_line = line, first_access = access),
              by = "pmid", na_matches = "never", relationship = "one-to-one") %>%
    mutate(also_earlier = !is.na(first_line))
stopifnot(!anyDuplicated(shared$id), nrow(shared) == nrow(review))
numbers <- data.frame(novelty = nrow(first), opened = sum(first$access != "S"),
    searched_full = sum(first$access == "F"), normalization = nrow(review),
    shared_pmids = sum(shared$also_earlier), additional_by_id = sum(!shared$also_earlier),
    total_by_id = nrow(first) + sum(!shared$also_earlier))
print(filter(shared, also_earlier))
print(numbers)
write_review(shared, file.path(out, "normalization_overlap.tsv"))
write_review(numbers, file.path(out, "source_totals.tsv"))
cat("Saved the distinct-source count in", out, "\n")
