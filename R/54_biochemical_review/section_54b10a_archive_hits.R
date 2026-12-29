# 54_biochemical_review/section_54b10a_archive_hits.R
# Which public archive records pointed to possible granule-cell DNA measurements?
# Unit    One GDS or SRA identifier, possibly reached by several queries.
# Inputs  Frozen GDS and SRA search JSON and saved accession and title fields in reviews/strand_biology/archive.
# Outputs tables/archive_queries.tsv, archive_members.tsv, archive_hits.tsv and candidate_series.tsv.
# From research/R in mariner_env run
# Rscript 54_biochemical_review/section_54b10a_archive_hits.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source_dir <- "../reviews/strand_biology/archive"
tables <- "54_biochemical_review/tables"
dir.create(tables,recursive=TRUE,showWarnings=FALSE)
databases <- c("gds","sra")
series <- c("GSE67292","GSE95599","GSE225372","GSE72700")
# These four queries were fixed by the reviewer. The database may
# ignore part of a phrase, so retain its actual translation and warnings.
terms <- c(
  Q1='("cerebellar granule" OR "granule cells" OR "granule neurons") AND (Dnmt3a OR "Dnmt3a_cKO" OR Tet3 OR "Neurod1-Cre") AND "Mus musculus"[Organism]',
  Q2='(cerebellum OR cerebellar) AND Dnmt3a AND "Mus musculus"[Organism]',
  Q3='("granule cells" OR "granule neuron" OR "granule cell") AND (bisulfite OR WGBS OR methylc OR oxbs) AND "Mus musculus"[Organism]',
  Q4='"MeCP2 nuclear dynamics" OR "MeCP2 nuclear dynamics in live neurons" OR "NeuroD1-EGFP-Rpl10a-JP241"')
query_limit <- 1000L
summary_limit <- 500L
batch_size <- 50L

# 1. Start from the list of IDs returned for each term. For example,
# the granule-cell MethylC series occurs in more than one GDS query.
searches <- members <- list()
for (db in databases) {
  records <- jsonlite::read_json(file.path(source_dir,paste0(db,"_search.json")))
  stopifnot(identical(names(records),names(terms)))
  for (key in names(terms)) {
    q <- records[[key]]
    ids <- unlist(q$idlist,use.names=FALSE)
    stopifnot(identical(q$original_query,terms[[key]]),as.integer(q$retstart)==0L,
              length(ids)==as.integer(q$count),length(ids)<=query_limit,!anyDuplicated(ids))
    searches[[length(searches)+1L]] <- data.frame(database=db,tag=key,
          query=terms[[key]],translated=q$querytranslation,records=length(ids),
          ignored=paste(unlist(q$warninglist$phrasesignored),collapse=" | "),
          unmatched=paste(unlist(q$warninglist$quotedphrasesnotfound),collapse=" | "),
          errors=paste(unlist(q$errorlist),collapse=" | "))
    members[[length(members)+1L]] <- data.frame(database=db,tag=key,rank=seq_along(ids),id=ids)
  }
}
searches <- bind_rows(searches)
members <- bind_rows(members)
print(select(searches,database,tag,records,ignored,unmatched))
print(filter(members,database=="gds",id=="200095599"))

# 2. The first occurrence determines the original summary batch. Do
# not deduplicate on title or accession. Many SRA experiments can
# belong to the same study.
hits <- members %>% mutate(position=row_number()) %>%
  group_by(database,id) %>%
  summarise(order=min(position),queries=paste(tag,collapse=","),.groups="drop") %>%
  arrange(order) %>% group_by(database) %>%
  mutate(order=row_number(),batch=(order-1L)%/%batch_size+1L) %>% ungroup()
stopifnot(all(table(hits$database)<=summary_limit))
# Only the accession and title outputs of ESummary survive. Keep their
# role distinct from membership, which comes only from the saved JSON.
descriptions <- bind_rows(lapply(databases,function(db) {
  data <- read.delim(file.path(source_dir,paste0(db,"_hits.tsv")),
                     quote="",comment.char="",colClasses="character")
  data.frame(database=db,data[c("id","accession","title")])
}))
missing <- anti_join(hits,descriptions,by=c("database","id"))
unused <- anti_join(descriptions,hits,by=c("database","id"))
if (nrow(missing)+nrow(unused)>0) {
  print(head(bind_rows(missing,unused)))
  stop("Unmatched archive identity")
}
hits <- left_join(hits,descriptions,by=c("database","id"),relationship="one-to-one")
print(hits %>% group_by(database) %>%
      summarise(records=n(),accessions=n_distinct(accession),batches=max(batch)))

# 3. These are the series explicitly discussed in the methods. One
# granule-cell label refers to the dentate gyrus, and the gene name
# alone does not distinguish between a deletion and a missense allele.
candidates <- filter(hits,database=="gds",accession %in% c(series,"GSM1868597"))
print(candidates[c("accession","queries","title")])
write_precise(searches,file.path(tables,"archive_queries.tsv"))
write_precise(members,file.path(tables,"archive_members.tsv"))
write_precise(hits,file.path(tables,"archive_hits.tsv"))
write_precise(candidates,file.path(tables,"candidate_series.tsv"))
cat("Saved",nrow(members),"query memberships and",nrow(hits),"summary IDs in",tables,"\n")
