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

# The saved copy hashes are independent of the new decoding.
copies <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"scratch/strand_biology")
x <- fresh("reading_checks.tsv")
saved <- fresh("reading_records.tsv")
attempts <- fresh("reading_attempts.tsv")
path <- file.path(copies,saved$format,paste0(saved$pmcid,".txt"))
sha <- function(f) digest::digest(file=f,algo="sha256",serialize=FALSE)
stopifnot(nrow(saved)==68L,nrow(attempts)==94L,all(file.exists(path)),
          all(vapply(path,sha,"")==saved$saved_sha256),
          all(file.size(path)==saved$saved_bytes))
match <- merge(x,saved,by=c("pmcid","format"),suffixes=c("_decoded","_logged"))
stopifnot(nrow(match)==nrow(x),all(match$doi_decoded==match$doi_logged),
          all(match$sha256==match$saved_sha256),all(match$bytes==match$saved_bytes),
          all(match$lines==match$saved_lines),all(match[format=="xml",pmid_decoded==pmid_logged]),
          all(match[format=="pmc",initial_ok]))
print(match[,.(files=.N,unique_responses=uniqueN(sha256)),by=format])
print(attempts[,.(records=.N),by=.(log,ok)])
stopifnot(!anyDuplicated(attempts[,.(log,pmcid)]))
# A file is attributed to the successful request, not to a previous
# unsuccessful request for the same accession. Preserve each response.
for (stage in unique(attempts$log)) {
  lines <- historical_log(paste0(stage,".log"))
  mapped <- attempts[log==stage]
  key <- sub("^([^ ]+ [^ ]+) .*","\\1",lines)
  stopifnot(identical(key,paste(mapped$utc,mapped$url)),
            identical(!grepl(" Unavailable ",lines,fixed=TRUE),mapped$ok))
}
check <- match[,.(format,pmcid,collection,local,bytes,sha256,lines,doi_decoded)]
write_precise(check,file.path(checks,"54b10_text_hashes.tsv"))

# IDs and every non-title field are exact, including absent PMCID,
# selection text and record order. Preserve source title differences
# before removing HTML tags/entities, punctuation and whitespace.
reader <- fresh("reading_list.tsv",classes="character")
original <- prior("references.tsv",classes="character")
fields <- setdiff(names(original),"title")
stopifnot(identical(reader$pmid,original$pmid))
compare_tables("54b10_expanded",reader[,..fields],original[,..fields],"pmid")
versions <- fresh("reading_versions.tsv",classes="character")
for (version in c("first","expanded")) {
  name <- if (version=="first") "references.log" else "references_expanded.log"
  ids <- which(!is.na(versions[[version]]))
  lines <- grep("^[0-9]+ ",historical_log(name),value=TRUE)
  stopifnot(identical(versions[ids,paste(pmid,doi,author,journal,pubdate)],lines))
}
titles <- merge(reader[,.(pmid,origin,title)],original[,.(pmid,title)],by="pmid",
                suffixes=c("_recovered","_pubmed"))
normalize <- function(x) {
  x <- gsub("</?i>","",x)
  x <- gsub("&amp;","&",x,fixed=TRUE)
  gsub("[[:punct:][:space:]–]+","",x)
}
titles[,same:=title_recovered==title_pubmed]
titles[,same_alphanumeric:=normalize(title_recovered)==normalize(title_pubmed)]
print(titles[,.(records=.N,identical=sum(same),words_agree=sum(same_alphanumeric)),by=origin])
write_precise(titles,file.path(checks,"54b10_titles.tsv"))
stopifnot(all(titles$same_alphanumeric),all(versions[is.na(first),pmid]=="36067881"))
cat("The original title presentation is preserved separately. No metadata was retrieved externally.\n")
