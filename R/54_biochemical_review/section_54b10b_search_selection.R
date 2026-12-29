# 54_biochemical_review/section_54b10b_search_selection.R
# How many papers on the reading list came from the five title and abstract searches?
# Unit    A retained PubMed ID and its full set of query memberships.
# Inputs  Query strings, translations, frozen citation table, hand-selected PMIDs and web query batches.
# Outputs tables/pubmed_queries.tsv, pubmed_members.tsv, pubmed_records.tsv, selected_sources.tsv and web_searches.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b10b_search_selection.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source_dir <- "../reviews/strand_biology"
tables <- "54_biochemical_review/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
read_record <- function(name)
  read.delim(file.path(source_dir,name),colClasses="character",quote="",comment.char="",na.strings="")
queries <- read_record("pubmed_queries.tsv")
interpreted <- jsonlite::read_json(file.path(source_dir,"pubmed/translations.json"))
listed <- read_record("pubmed/citations.tsv")
selection <- read_record("literature_selection.tsv")
web <- read_record("web_queries.tsv")
query_limit <- 800L
batch_size <- 75L

# 1. The original PubMed response files were not retained. Start at
# the recorded tag sets for each PMID, including multiple-query hits.
stopifnot(identical(queries$tag,names(interpreted)),!anyDuplicated(listed$pmid),
          !anyNA(listed$pmid),!anyNA(listed$tags),!anyDuplicated(selection$pmid))
queries$translated <- unlist(interpreted,use.names=FALSE)
members <- listed %>% mutate(file_row=row_number()) %>%
  select(pmid,file_row,tags) %>% tidyr::separate_longer_delim(tags,delim=",") %>%
  rename(tag=tags) %>% arrange(match(tag,queries$tag),file_row)
stopifnot(!anyDuplicated(members[c("pmid","tag")]),all(members$tag %in% queries$tag))
queries <- left_join(queries,count(members,tag,name="records"),by="tag",
                     relationship="one-to-one")
stopifnot(all(queries$records<=query_limit))
print(queries[c("tag","records")])

# 2. Deduplicate by PMID. Two entries can share their title because
# a manuscript and its journal article can have different identifiers.
records <- members %>% group_by(pmid) %>%
    summarise(first=min(file_row),tags=paste(tag,collapse=","),n_queries=n(),.groups="drop") %>%
    arrange(first) %>% mutate(batch=(row_number()-1L)%/%batch_size+1L)
records <- left_join(records,select(listed,-tags),by="pmid",relationship="one-to-one")
same_title <- records %>% group_by(title) %>% filter(n()>1) %>% ungroup()
print(same_title[c("pmid","doi","tags")])
cat(sum(is.na(records$doi)),"records lack a DOI and",sum(is.na(records$pmcid)),
    "lack a PMC ID in the exported fields\n")

# 3. Treat the reading list as a manual decision. The absence of an
# article from this search can coexist with a deliberate full-text review.
selected <- selection %>% mutate(position=row_number()) %>%
   left_join(select(records,pmid,tags,n_queries),by="pmid",relationship="one-to-one") %>%
   mutate(in_search=!is.na(tags))
not_in_search <- anti_join(selection,records,by="pmid")
not_selected <- anti_join(records,selection,by="pmid")
print(table(selected$study_type,selected$in_search))
print(filter(selected,pmid=="36070377"))
# Only the order and strings of the separate web searches were saved.
# Batches 1–6 preceded consultation of the lab results.
web <- web %>% mutate(batch=as.integer(batch),item=as.integer(item),
                      before_lab_review=batch<=6L)
stopifnot(!anyDuplicated(web[c("batch","item")]))
print(table(web$before_lab_review))
write_precise(queries,file.path(tables,"pubmed_queries.tsv"))
write_precise(members,file.path(tables,"pubmed_members.tsv"))
write_precise(records,file.path(tables,"pubmed_records.tsv"))
write_precise(selected,file.path(tables,"selected_sources.tsv"))
write_precise(web,file.path(tables,"web_searches.tsv"))
cat(nrow(records),"distinct IDs,",nrow(not_selected),"outside the reading list,",
    nrow(not_in_search),"selected outside PubMed search. Tables in",tables,"\n")
