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
# The two logged revisions differ in argument availability only.
# Normalize the default path literally, then require identity of the
# whole remaining program. The initial call supplied neither option.
original <- "../investigations/polycomb"
current <- readLines(file.path(original,"code/side_response.py"))
before <- readLines(file.path(original,"logs/side_response_before_extras.py.txt"))
refit <- readLines(file.path(original,"logs/side_response_refit.py.txt"))
no_terms <- sub(",terms=None):","):",current,fixed=TRUE)
no_terms <- sub(" if terms is None else list(terms)","",no_terms,fixed=TRUE)
stopifnot(identical(no_terms,refit))
primary <- sub(",extra=()","",no_terms,fixed=TRUE)
primary <- primary[trimws(primary)!="parts+=list(extra)"]
stopifnot(identical(primary,before))
cat("Before-extras and refit sources identical after removing optional terms\n")
cat("Full current checked rosters and age estimates in check_29s01_04.R\n")
