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
out <- "29_raw/tables"
# The historical pandas export round-trips the landmark columns
# in their original single precision. Restore this before comparing.
# Allow mixed-source Fold/FDR decimal formatting to 2e-13 relative,
# and the double-precision log2(CPM) and arithmetic means to 2e-13.
same32 <- c("me3_d","e_me3_d","k36me2_d","ac_d","ub_d","ring_c","ring_m","ring_d")
site_check <- function(name,label,keys) {
  a <- new(name)
  b <- old(name)
  fields <- intersect(names(b),same32)
  b[,(fields):=lapply(.SD,float32),.SDcols=fields]
  numerical <- setdiff(names(a)[vapply(a,is.double,TRUE)],fields)
  if ("ring_FDR" %in% numerical) {
    setorderv(a,keys)
    setorderv(b,keys)
    stopifnot(all(abs(a$ring_FDR-b$ring_FDR)<=2e-13*abs(b$ring_FDR)))
  }
  compare_tables(paste0("29r04_",label),a,b,keys,numerical,atol=2e-13,rtol=2e-13,
                 thresholds=list(map30_LFC=0,ring_FDR=.05,ring_Fold=0))
}
for (region in c("exact","window"))
  site_check(paste0("ring_overlap_",region,".tsv.gz"),region,c("landmark","ring_source_row"))
site_check("ring_site_support.tsv.gz","sites","landmark")
site_check("ring_new_sites.tsv","new","landmark")
name <- "ring_peak_denominators.tsv"
compare_tables("29r04_denominators",new(name),old(name),c("group","window","direction"))
print(new("event_annotation_source.tsv"))
print(new("ring_site_support.tsv.gz")[,.(n=.N,called=sum(ring_gain),broad=sum(window_ring_gain),
           primary=sum(map30_plus),repeated=sum(map30_both_strict)),by=relative_new])
