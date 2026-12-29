source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
study <- "../reviews/strand_biology"
tables <- "54_biochemical_review/tables"
checks <- "verification/chromatin/fields"
read_tsv <- function(path, name, classes=NA) {
  f <- file.path(path,name)
  as.data.table(read.delim(f,check.names=FALSE,na.strings=c("NA",""),colClasses=classes))
}
prior <- function(name,...) read_tsv(study,name,...)
fresh <- function(name,...) read_tsv(tables,name,...)

reference <- file.path("verification/chromatin/54b_reference",Sys.getenv("BAP1_BIOCHECK","second"))
replayed <- function(name,...) read_tsv(reference,name,...)
historical_log <- function(name) readLines(file.path(study,name))

# Restore quoted fields from TSV records exactly. Numeric accession
# strings remain labels here. Original plain-text query files preserve
# their literal quote marks.
plain <- function(file) as.data.table(read.delim(file.path(study,file),colClasses="character",
                       quote="",comment.char="",na.strings=""))
hits <- fresh("archive_hits.tsv",classes="character")
queries <- fresh("archive_queries.tsv",classes="character")
members <- fresh("archive_members.tsv",classes="character")
counts <- grep("^(sra|gds)",historical_log("archive_scan.log"),value=TRUE)
for (db in c("gds","sra")) {
  previous <- plain(paste0("archive/",db,"_hits.tsv"))
  local <- hits[database==db]
  stopifnot(identical(local$id,previous$id),
            all(as.integer(local$batch)==ceiling(seq_len(nrow(local))/50)))
  compare_tables(paste0("54b10_",db),local[,names(previous),with=FALSE],previous,"id")
  source_json <- jsonlite::fromJSON(file.path(study,"archive",paste0(db,"_search.json")))
  for (q in names(source_json)) {
    tag_id <- paste(db,q)
    verify <- counts[startsWith(counts,tag_id)]
    group <- queries[database==db & tag==q]
    ids <- members[database==db & tag==q]
    stopifnot(identical(ids$id,source_json[[q]]$idlist),length(verify)==1L,
          startsWith(verify,paste(tag_id,group$records)),
          identical(group$query,source_json[[q]]$original_query),
          identical(group$translated,source_json[[q]]$querytranslation))
    flags <- unlist(group[,.(ignored,unmatched,errors)])
    for (flag in flags[!is.na(flags)]) for (term in strsplit(flag," | ",fixed=TRUE)[[1]])
       stopifnot(grepl(term,verify,fixed=TRUE))
  }
}
cat(nrow(members),"frozen ESearch memberships and all query warnings agree.\n")
rows <- historical_log("pubmed.log")
record <- fresh("pubmed_records.tsv",classes="character")
pub <- plain("pubmed/citations.tsv")
stopifnot(identical(record$pmid,pub$pmid),all(as.integer(record$batch)==ceiling(seq_len(nrow(pub))/75)),
          paste(nrow(record),"unique citations") %in% rows)
compare_tables("54b10_pubmed",record[,names(pub),with=FALSE],pub,"pmid")
tags <- fresh("pubmed_queries.tsv",classes="character")
compare_tables("54b10_terms",tags[,.(tag,query)],plain("pubmed_queries.tsv"),"tag")
stopifnot(identical(trimws(grep("^Q",rows,value=TRUE)),tags[,paste(tag,records,"records")]))
web <- fresh("web_searches.tsv",classes="character")
compare_tables("54b10_web",web[,.(batch,item,query)],plain("web_queries.tsv"),c("batch","item"))
selected <- fresh("selected_sources.tsv",classes="character")
manual <- plain("literature_selection.tsv")
compare_tables("54b10_manual",selected[,names(manual),with=FALSE],manual,"pmid")
stopifnot(all((selected$pmid %in% pub$pmid)==as.logical(selected$in_search)))
print(table(selected$study_type,selected$in_search))
cat("PubMed membership is supplied at the deduplicated citation stage. Original search results are absent.\n")
