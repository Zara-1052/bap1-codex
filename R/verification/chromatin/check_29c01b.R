source("verification/chromatin/compare_printed.R")
source("shared/formats.R")
source("shared/precision.R")
reference <- "../investigations/polycomb/results"
retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb")
record <- function(path,...,chars=character()) {
  t <- fread(file.path(path,...),sep="\t",dec=".",na.strings=c("NA",""),integer64="double",
             colClasses=if (length(chars)) list(character=chars) else NULL)
  for (q in names(t)[vapply(t,is.character,TRUE)]) set(t,i=which(t[[q]]==""),j=q,value=NA_character_)
  t
}
old <- function(name,...) record(reference,name,...)
new <- function(name,...) record(out,name,...)
source("29_coding/gene_regions.R")
out <- "29_coding/tables"
original <- readLines("../investigations/polycomb/logs/me1_candidates.log")
stopifnot(any(grepl("y.chrom.isin(MAJOR).all()",original,fixed=TRUE)),any(grepl("AssertionError",original)))
bad <- new("historical_contigs.tsv")
meta <- old("h3k27me1_sources.tsv")
path <- meta[label=="dpa_initial",path]
prior <- fread(path)[!seqnames %in% major,.(version="dpa_initial",chrom=seqnames,start,end,Fold,FDR)]
compare_tables("29c01b_rejected",bad,prior,coordinates)
x <- new("historical_extra_intervals.tsv")
y <- old("h3k27me1_candidates.tsv")
compare_tables("29c01b_candidates",x[,names(y),with=FALSE],y,c("version","bed","max_gap"))
stopifnot(nrow(bad)==18L,sum(x$difference!=0)==18L,all(x$difference==x$components-x$major),
           x[version=="v2" & bed=="curated" & max_gap== -1L,difference]==0L)
cat("Non-primary rows",nrow(bad),"with",sum(bad$FDR<.05),"significant calls. Curated v2 unchanged.\n")
