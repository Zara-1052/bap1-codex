# 94_claims/historical/section_94q23b_earlier_issues.R
# Which RING1B conclusions appeared only in the later review?
# Unit is a proposed correction to the report or its summary.
# Inputs are the original 67-item writer, both target versions and the 70
# items from 94q23. Output in 94_claims/historical includes issues.tsv,
# changed_fields.tsv, additions.tsv, retained.tsv and quote_counts.tsv.
# Working directory is research/R
# Rscript 94_claims/historical/section_94q23b_earlier_issues.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/archive.R")
source("94_claims/review_records.R")
out <- "94_claims/historical"
stage <- "94_claims/tables/final/issues.tsv"
draft <- "e2545b11eae5e39e0793f1b9e5f00335b5c53788"
versions <- c(before="f29e5be",after="f162843")

# 1. Read only the archived text. Preserve the exact issue IDs because
# the new items were inserted into the middle of the second list.
file <- tempfile(fileext=".txt")
command <- c("--no-pager","--no-optional-locks","-C","..","cat-file","blob",draft)
stopifnot(system2("git",command,stdout=file,env="GIT_NO_LAZY_FETCH=1")==0L)
cat(draft,digest::digest(file=file,algo="sha256"),"\n")
old <- read_records(file)
labels <- c("R","S","A")
constants <- lapply(setNames(labels,labels),function(k) record_value(assigned_record(old,k)))
items <- record_value(assigned_record(old,"ISSUES"),constants)
earlier <- bind_rows(lapply(items,as.data.frame))
released <- read.delim(stage,quote='"',comment.char="",colClasses="character",na.strings=NULL)
stopifnot(!anyDuplicated(earlier$id), !anyDuplicated(released$id))
print(count(earlier,file,severity))
write_review(earlier,file.path(out,"issues.tsv"))

# 2. A new qualification about duplicates is a change of interpretation.
# A revised quotation can also reflect a document edit during review.
# Keep the problem, source, quotation and suggested text separate.
new_issues <- anti_join(released,earlier,by="id")
absent <- anti_join(earlier,released,by="id")
if(nrow(absent)) print(absent)
print(select(new_issues,id,file,quote))
write_review(new_issues,file.path(out,"additions.tsv"))
common <- inner_join(earlier,released,by="id",relationship="one-to-one",
                     suffix=c("_earlier","_released"))
fields <- setdiff(names(earlier),"id")
difference <- function(name) {
  a <- common[[paste0(name,"_earlier")]]
  b <- common[[paste0(name,"_released")]]
  data.frame(id=common$id,field=name,earlier=a,released=b) %>%
    filter(earlier!=released)
}
changed <- bind_rows(lapply(fields,difference))
retained <- earlier %>% transmute(id,stage=ifelse(id %in% changed$id,"reworded","unchanged"))
print(count(retained,stage))
print(filter(changed,id=="R25"))
write_review(changed,file.path(out,"changed_fields.tsv"))
write_review(retained,file.path(out,"retained.tsv"))

# 3. The two readers need to know which quotation can safely be found
# in which file. One quote can be a substring of its longer successor.
# Count nonoverlapping literal matches across the complete document.
quote_hits <- function(text,quote) {
    index <- gregexpr(quote,text,fixed=TRUE)[[1]]
    if(index[1L]==-1L) 0L else length(index)
}
occurrences <- list()
for (version in versions) for (target in unique(released$file)) {
  text <- paste(archive_lines(version,target),collapse="\n")
  search <- bind_rows(earlier=earlier,released=released,.id="list") %>%
    filter(file==target) %>% select(list,id,file,quote)
  search$version <- version
  search$matches <- vapply(search$quote,function(q) quote_hits(text,q),integer(1))
  occurrences[[paste(version,target)]] <- search
}
results <- bind_rows(occurrences)
print(count(results,list,version,matches))
print(filter(results,matches!=1L))
write_review(results,file.path(out,"quote_counts.tsv"))
cat("Saved",nrow(earlier),"earlier records with",nrow(changed),"changed fields in",out,"\n")
