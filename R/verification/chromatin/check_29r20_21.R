source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("shared/measurements.R")
out <- "29_raw/tables/history"
name <- "history_sources.tsv"
compare_tables("29r20_sources",new(name),old(name),"file")
name <- "history_support.tsv"
compare_tables("29r20_support",new(name),old(name),c("mark","condition"))
# Reconstruct the first failed roster check. Match the exact
# independent BEDTools multiinter and merge intervals for all
# 8 versions. The scientific section uses R cumulative support.
receipt <- new("history_ac_sheet.tsv")
stopifnot(all(receipt$first_error!="No error"),sum(receipt$present_in_short_sheet)==6L)
log <- readLines("../investigations/polycomb/logs/history_early.log")
stopifnot(any(grepl("AssertionError",log)),any(grepl("assert len(sheet)==8",log,fixed=TRUE)))
raw <- readRDS(file.path(out,"p12_library_support.rds"))
intervals <- readRDS(file.path(out,"p12_intervals.rds"))
source_files <- new("history_sources.tsv")
scratch <- tempfile("repeated_peaks_")
dir.create(scratch)
bedtools <- file.path(R.home("bin"),"../../../../bin/bedtools")
if (!file.exists(bedtools)) bedtools <- Sys.which("bedtools")
stopifnot(nzchar(bedtools))
print(system2(bedtools,"--version",stdout=TRUE))
for (panel in names(intervals)) {
  locations <- source_files$file[match(colnames(raw[[panel]]),basename(source_files$file))]
  stopifnot(all(file.exists(locations)))
  paths <- vapply(seq_along(locations),function(i) {
    x <- fread(locations[i],header=FALSE,select=1:3)
    setorderv(x,names(x))
    f <- file.path(scratch,paste0(panel,i,".bed"))
    fwrite(x,f,col.names=FALSE,sep="\t")
    f
  },"")
  pieces <- file.path(scratch,paste0(panel,".bed"))
  status <- system2(bedtools,c("multiinter","-i",paths),stdout=pieces)
  stopifnot(status==0L)
  segments <- fread(pieces,select=1:4,header=FALSE)[V4>=2L,.(V1,V2,V3)]
  repeated <- file.path(scratch,"selected.bed")
  fwrite(segments,repeated,col.names=FALSE,sep="\t")
  merged <- file.path(scratch,"merged.bed")
  stopifnot(system2(bedtools,c("merge","-i",repeated),stdout=merged)==0L)
  full <- fread(merged,header=FALSE,col.names=c("chrom","start","end"))[end-start>=150L]
  key <- c("chrom","start","end")
  compare_tables(paste0("29r20_",panel),intervals[[panel]][,..key],full,key)
}
# The pandas exports of the original plot signals were binary32.
# Recover them before checking all dates, assignments, uncalled sites
# and endpoint decisions. Direct readout decimals allow 2e-13 error.
single <- c("e_me3_d","e_ub_d","e_ac_d","ub_d","ac_d","me3_d","k36me2_d")
for (group in c("sites.tsv.gz","acquired.tsv")) {
  name <- paste0("history_",group)
  x <- new(name)
  y <- old(name)
  stopifnot(identical(x$landmark,y$landmark))
  y[,(single):=lapply(.SD,float32),.SDcols=single]
  compare_tables(paste0("29r21_",sub("[.].*$","",group)),x,y,"landmark",
             c("raw_ref_ctrl","raw_ref_mut","raw_logFC","raw_FDR"),atol=0,rtol=2e-13,
             thresholds=list(raw_logFC=0,raw_FDR=.05))
}
name <- "history_overview.tsv"
x <- new(name)
y <- old(name)
cols <- grep("_median$",names(y),value=TRUE)
single <- cols[!startsWith(cols,"raw_")]
y[,(single):=lapply(.SD,float32),.SDcols=single]
compare_tables("29r21_summary",x,y,"group",setdiff(cols,single),atol=2e-13)
name <- "history_rates.tsv"
compare_tables("29r21_rates",new(name),old(name),c("subset","endpoint"),
   c("case_rate","other_rate","diff","diff_lo","diff_hi","rr","rr_lo","rr_hi","fraction_events_captured"),
   atol=1e-12,rtol=1e-13,thresholds=list(rr=1,rr_lo=1,rr_hi=1))
print(x[,.(group,n,adult_new,P12_me3_new,raw_gain,always_gain,stringent_ring)])
