# Rscript verification/contacts/check_92r78.R
source("verification/contacts/compare.R")
p <- "92_provenance/tables/read_scope"
m <- "../reviews/opus_audit/coverage_matrix"
read <- function(name) fread(file.path(p,paste0(name,".tsv")))
get_log <- function(name) readLines(file.path(m,"logs",paste0(name,".log")))
raw <- strsplit(grep("^INVMAP",get_log("scope_checks_2"),value=TRUE),"\t")
old <- rbindlist(lapply(raw,function(x) data.table(study=x[2],FINDINGS_links=as.integer(sub(".*=","",x[3])),
                                          reviews=sub("reviews=","",x[4]))))
x <- read("investigation_map")
checks <- list(check_columns(x[study %in% old$study],old,"all earlier summary links",keys="study",
                             fields="FINDINGS_links"))
delta <- merge(old,x,by="study",all=TRUE,suffixes=c("_then","_now"))
as_set <- function(value) {
    if (is.na(value) || value=="none") return(character())
    strsplit(value,",",fixed=TRUE)[[1L]]
}
difference <- function(later,prior) paste(setdiff(as_set(later),as_set(prior)),collapse=",")
delta[,`:=`(lost=mapply(difference,reviews_then,reviews_now),
           added=mapply(difference,reviews_now,reviews_then))]
write_precise(delta,"verification/contacts/92r7_review_changes.tsv")
print(delta[is.na(reviews_then) | nzchar(lost)])
stopifnot(nrow(old)==46L,!any(nzchar(delta$lost)))
new <- file.path(p,"historical_matrix.tsv")
saved <- file.path(m,"coverage.tsv")
stopifnot(identical(unname(tools::md5sum(new)),unname(tools::md5sum(saved))))
load_matrix <- function(file) read.delim(file,check.names=FALSE,comment.char="",quote='"',
                                         stringsAsFactors=FALSE,colClasses="character",na.strings=NULL)
checks$matrix <- check_columns(load_matrix(new),load_matrix(saved),"every released claim",keys="row_id")
log <- get_log("gen_coverage")
priorities <- read("coverage_priorities")
revised <- strsplit(grep("^TALLY\tpriority",log,value=TRUE),"\t")
expected <- rbindlist(lapply(revised,function(x) data.table(priority=sub("^priority=","",x[2]),
                               N=as.integer(sub("rows=","",x[3])))))
checks$after <- check_columns(priorities[version=="after"],expected,"final priorities",keys="priority")
before <- grep("priority_counts=",log,value=TRUE)
for (i in seq_along(before)) {
    assignments <- strsplit(gsub("[{}']","",sub(".*priority_counts=","",before[i])),", ")[[1L]]
    expected <- data.table(priority=sub(": .*","",assignments),N=as.integer(sub(".*: ","",assignments)))
    checks[[paste0("before",i)]] <- check_columns(priorities[version=="before"],expected,
               paste("initial priorities",i),keys="priority")
}
groups <- strsplit(grep("^WAVE3",log,value=TRUE),"\t")
units <- rbindlist(lapply(groups,function(x) data.table(wave3_unit=x[2],claims=x[3])))
checks$units <- check_columns(read("coverage_units")[version=="after"],units,"assigned row order",keys="wave3_unit")
checks$totals <- check_columns(read("coverage_totals")[version=="after"],
         data.table(n=82,assigned=32,unassigned=50,sibling=32),"assignment totals")
write_comparisons(checks,"92r78.tsv")
