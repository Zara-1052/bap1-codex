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
source("29_me1_prediction/assay_inputs.R")
out <- prediction_root
replay <- Sys.getenv("BAP1_MP_REPLAY")
log <- readLines("logs/chromatin/replay_29mp.initial.1.log")
stopifnot(any(grepl("undefined columns selected",log,fixed=TRUE)))
x <- new("restored_length.tsv.gz")
stopifnot(nrow(x)==11509L,max(abs(x$ln_clean-log(x$bp)))<1e-12)
for (phase in c("initial","all")) {
  source <- file.path(replay,phase,"current/results")
  for (type in c("scores","regions")) {
    name <- paste0("me1_validation_",phase,"_",type,".tsv")
    tag <- paste0("29mp05_",phase,"_",type)
    if (type=="scores") {
      key <- c("scope","version","model")
      fields <- c("Q2","score_error","point_error","coefficient_error")
    } else {
      key <- c("nomination","mark")
      fields <- c("estimate","low","high","max_error")
    }
    y <- record(source,name)
    compare_tables(tag,new(name),y,key,fields,1e-9)
    if (phase=="initial") compare_tables(paste0(tag,"_replay"),y,old(name),key,fields,1e-10)
  }
}
w <- old("me1_within_initial_weights.tsv.gz")[mode=="map30" & area=="internal" & match=="equal",
                                           .(choice=nomination,id,high,low)]
x <- new("independent_pairs.tsv.gz")
compare_tables("29mp06_pairs",x[,.(choice,id,high,low)],w,c("choice","id"))
cat("Verified formula refits, restoration of ln_clean and count-derived block IDs.\n")
