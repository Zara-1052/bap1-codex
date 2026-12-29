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

# Capture the original script at the exclusion, including the raw file row.
# Check duplicates and every visible call against a byte-identical source log.
log <- historical_log("mismatch.log")
stopifnot(identical(log,readLines(file.path(reference,"mismatch.log"))))
calls <- fresh("non_cg_calls.tsv")
old <- replayed("excluded.tsv")
compare_tables("54b02_each_call",calls[,names(old),with=FALSE],old,c("gsm","file_row"))
stopifnot(nrow(old)==1071L,all(calls$flag==ifelse(calls$call=="Z","+","-")),
          all(!calls$published))
labels <- fresh("call_labels.tsv")
shifts <- fresh("coordinate_shifts.tsv")
tri <- fresh("triplets.tsv")
for (sample in unique(calls$gsm)) {
  rows <- log[startsWith(log,sample)]
  counter <- rows[11L]
  example <- calls[gsm==sample][1:10,paste(gsm,position,window,call)]
  stopifnot(identical(rows[1:10],example))
  counts <- shifts[gsm==sample]
  hits <- sprintf("(%s, True): %d",counts$shift,counts$cg)
  misses <- sprintf("(%s, False): %d",counts$shift,counts$non_cg)
  cells <- with(labels[gsm==sample], sprintf("('%s', '%s'): %d",call,base,n))
  for (part in c(hits,misses,cells)) stopifnot(grepl(part,counter,fixed=TRUE))
  ranked <- tri[gsm==sample][1:15,sprintf("('%s', %d)", triplet,n)]
  stopifnot(endsWith(counter,paste0("[",paste(ranked,collapse=", "),"]")))
}
qc <- read_tsv("54_enzyme_controls/tables","counts/qc.tsv")
observed <- qc[chrom=="1" & gsm %in% calls$gsm,.(gsm,cg=valid,non_cg)]
compare_tables("54b02_versus_54e02",shifts[shift==0,.(gsm,cg,non_cg)],observed,"gsm")
print(shifts)
cat(nrow(calls),"non-CG calls,",uniqueN(calls,by=c("gsm","position")),
    "unique library/position pairs. All displayed windows and counters match.\n")
