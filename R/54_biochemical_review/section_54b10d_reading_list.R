# 54_biochemical_review/section_54b10d_reading_list.R
# Which records connect the reading list to independent accession evidence?
# Unit    One PMID from the first list or the expanded 52-paper list.
# Inputs  54b10b–c citation records, 29rg03 article IDs, and both original PubMed resolution logs.
# Outputs tables/reading_list.tsv, citation_candidates.tsv and reading_versions.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b10d_reading_list.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source_dir <- "../reviews/strand_biology"
tables <- "54_biochemical_review/tables"
pubmed <- read.delim(file.path(tables,"pubmed_records.tsv"),colClasses="character")
reading <- read.delim(file.path(tables,"reading_records.tsv"),colClasses="character")
selected <- read.delim(file.path(tables,"selected_sources.tsv"),colClasses="character")
indexed <- read.delim("29_reagents/tables/indexed_records.tsv",colClasses="character")

# 1. The two logs preserve PMID, DOI, first author, source and date.
# In these records the first author is surname and initials. Allow
# spaces in the journal and keep variable precision in the dates.
resolve <- function(log) {
  lines <- readLines(file.path(source_dir,log))
  ids <- lines[!grepl("^20[0-9]{2}-",lines)]
  m <- regexec("^([0-9]+) ([^ ]+) ([^ ]+ [^ ]+) (.+) ([12][0-9]{3}.*)$",ids)
  fields <- regmatches(ids,m)
  if (any(lengths(fields)!=6L)) stop("Inspect ",ids[which(lengths(fields)!=6L)[1]])
  data <- as.data.frame(do.call(rbind,fields)[,-1])
  names(data) <- c("pmid","doi","author","journal","pubdate")
  stopifnot(!anyDuplicated(data$pmid))
  data
}
first <- resolve("references.log")
expanded <- resolve("references_expanded.log")
additions <- anti_join(expanded,first,by="pmid")
removed <- anti_join(first,expanded,by="pmid")
print(additions)
print(removed)
versions <- full_join(mutate(first,first=row_number()),mutate(expanded,expanded=row_number()),
                      by=names(first),relationship="one-to-one")
stopifnot(identical(selected$pmid,expanded$pmid))

# 2. Independently identify PMC numbers and titles. Use the retained
# PubMed search record if available, then Europe PMC, then the saved
# full-text title. Differences in markup and punctuation are retained.
candidates <- bind_rows(
   transmute(pubmed,pmid,pmcid,doi,title,origin="PubMed citation"),
   indexed %>% filter(database=="MED") %>%
     transmute(pmid=id,pmcid,doi,title,origin=paste("Europe PMC",collection)),
   reading %>% filter(format=="xml") %>%
     transmute(pmid,pmcid,doi,title,origin="PMC XML title")) %>%
  semi_join(selected,by="pmid") %>% mutate(priority=row_number())
candidate_check <- left_join(candidates,select(expanded,pmid,log_doi=doi),by="pmid",
                             relationship="many-to-one") %>%
   mutate(agrees=tolower(doi)==tolower(log_doi))
conflict <- filter(candidate_check,is.na(agrees)|!agrees)
if (nrow(conflict)) {
  print(conflict)
  stop("Inspect PMID and DOI assignments")
}
missing <- anti_join(expanded,candidates,by="pmid")
if (nrow(missing)) {
  print(missing)
  stop("No source for these titles")
}

# 3. Keep conflicting or repeated accession records visible before
# choosing a title source. The original manual topic and evidence
# assignments are separate from the automated identifiers.
variants <- candidates %>% group_by(pmid) %>%
    summarise(n=n(),pmc_ids=n_distinct(pmcid,na.rm=TRUE),.groups="drop")
stopifnot(all(variants$pmc_ids<=1L))
best <- candidates %>% group_by(pmid) %>% slice_min(priority,n=1L) %>% ungroup()
candidate_check$used <- candidate_check$priority %in% best$priority
list_data <- left_join(expanded,select(best,pmid,pmcid,title,origin),
                       by="pmid",relationship="one-to-one") %>%
  left_join(selected,by="pmid",relationship="one-to-one") %>%
  mutate(url=paste0("https://doi.org/",doi),in_first_list=pmid %in% first$pmid,
         has_saved_text=pmcid %in% reading$pmcid,
         metadata_only=grepl("metadata only",evidence,fixed=TRUE))
print(table(list_data$origin))
print(table(list_data$study_type,list_data$in_first_list))
print(filter(list_data,metadata_only) %>% select(pmid,doi,topic,evidence))
write_precise(versions,file.path(tables,"reading_versions.tsv"))
write_precise(candidate_check,file.path(tables,"citation_candidates.tsv"))
write_precise(list_data,file.path(tables,"reading_list.tsv"))
cat(nrow(list_data),"selected records. Saved the two versions and all matching sources in",tables,"\n")
