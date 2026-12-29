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
out <- "29_ub_dependence/tables/first"
folder <- file.path(Sys.getenv("BAP1_CROSS_REPLAY"),"first")
prefix <- "cross_primary_"
keys <- c("panel","definition","fit","mode","scale")
fixed <- c("n_eligible","splits","positive","nchrom","p12_n","adult_n","rep")
# The earlier method used a 1e-6 moment criterion, with
# materially different stopping codes. Keep the 1e-6 absolute
# bound on derived summaries, requiring exact thresholds.
for (name in c("effects.tsv","samples.tsv.gz")) {
  x <- new(paste0(prefix,name))
  y <- record(folder,paste0(prefix,name))
  key <- c(keys,if (name=="effects.tsv") "contrast" else "sample")
  fields <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c(key,fixed))
  compare_tables(paste0("29x04_",sub("[.].*","",name)),x,y,key,fields,1e-6,1e-6,
       thresholds=list(adult=0,early=0,interaction=0,adult_low=0,adult_high=0,low=0,high=0))
  if (name=="effects.tsv") {
    z <- old(paste0(prefix,name))
    before <- merge(y,z,by=key,suffixes=c("_first","_final"))
    for (field in c("early","adult","interaction","adult_low","adult_high","low","high")) {
      a <- before[[paste0(field,"_first")]]
      b <- before[[paste0(field,"_final")]]
      cat(field,"max absolute shift",max(abs(a-b)),"sign changes",sum(sign(a)!=sign(b)),"\n")
    }
    write_precise(before,"verification/chromatin/29x04_solver_impact.tsv")
  }
}
cat("Verified pre-refinement sensitivity with corrected row join.\n")
