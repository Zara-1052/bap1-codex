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
# These membership matrices were omitted from the saved reference.
# A new isolated run reads the retained panels and original weights,
# with 29r01 and 29r03 rebuilding from the new R versions. Apply 1e-10
# to fitted weights and 2e-14 to the raw transformations, with exact
# IDs and indicator decisions. Compare the first release separately.
out <- "29_raw/tables"
archive <- Sys.getenv("BAP1_RAW_REPLAY")
if (!nzchar(archive)) stop("Run replay_29r01.py first")
w <- readRDS(file.path(out,"raw_weights.rds"))
a <- rbindlist(lapply(w,function(x)data.table(landmark=rownames(x),upper=x[,1L],lower=x[,2L])),idcol="group")
b <- record(archive,"weights.tsv.gz")
compare_tables("29r01_replay",a,b,c("group","landmark"),c("upper","lower"),atol=1e-10,
   thresholds=list(upper=0,lower=0))
a <- readRDS(file.path(out,"early_fragment_assignments.rds"))
b <- record(archive,"early.tsv.gz")
compare_tables("29r03_replay",a[,!"cutoff"],b,c("mode","definition","scope","landmark"),"score",atol=2e-14)
a <- new("ring_rates_pre_zero_fix.tsv")
b <- record(archive,"initial_ring_rates.tsv")
compare_tables("29r05_replay",a,b,c("subset","endpoint"),
   c("case_rate","other_rate","diff","diff_lo","diff_hi","rr","rr_lo","rr_hi","fraction_events_captured"),
   atol=1e-12,rtol=1e-13,thresholds=list(rr=1,rr_lo=1,rr_hi=1))
