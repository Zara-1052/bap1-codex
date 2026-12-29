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
out <- "29_coding/tables"
name <- "within_influence_peaks.tsv.gz"
a <- new(name)
b <- old(name)
stopifnot(identical(a$block,b$block),identical(a$id,b$id))
compare_tables("29c22_peak_bases",a,b,"block")
name <- "within_influence_blocks.tsv.gz"
compare_tables("29c22_masses",new(name),old(name),"block",c("high","low"),atol=1e-12,
               thresholds=list(high=0,low=0))
print(new(name)[high+low>0,.(n=.N,genes=uniqueN(id)),by=.(adult_ever,adult_new)])
