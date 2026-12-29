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
out <- "29_regions/tables"
source <- old("regional_input_sources.tsv")
stopifnot(!anyDuplicated(source$run))
totals <- source[,.(runs=.N,spots=sum(spots),bases=sum(bases),original_bytes=sum(bytes)),by=gsm]
compare_tables("29i02_totals",new("regional_input_totals.tsv"),totals,"gsm")
stopifnot(uniqueN(totals,by=c("spots","bases","original_bytes"))==1L)
print(totals)
