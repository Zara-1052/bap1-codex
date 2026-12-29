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
source("29_regions/regional_matching.R")
out <- regional_root
archive <- Sys.getenv("BAP1_REGIONAL_MATCH")
if (!nzchar(archive)) stop("Use replay_29i09.py with a fresh BAP1_REGIONAL_MATCH")
actual <- new("regional_selected.tsv.gz")
expected <- record(archive,"members.tsv.gz")
compare_tables("29i09_selections",actual,expected,c("score","scope","landmark"),"value",atol=1e-12)
fields <- c("score","scope","model","supported","reason")
compare_tables("29i09_source_support",record(archive,"balance.tsv")[,..fields],
               old("regional_balance.tsv")[,..fields],fields[1:3])
keys <- record(archive,"terms.tsv")
inputs <- regional_inputs()
for (i in seq_len(nrow(keys))) {
  row <- keys[i]
  included <- actual[score==row$score & scope==row$scope]
  d <- inputs$sites[match(included$landmark,landmark)]
  x <- regional_covariates(d,row$model)
  stopifnot(nrow(x)==row$n)
  # The historical means of the two baseline halves were written
  # into the program's generic control columns at this late step.
  names <- colnames(x)
  if (startsWith(row$model,"baseline_")) names <- sub("_c_[AB]$","_c",names)
  if (ncol(x)) stopifnot(identical(paste(names,collapse=","),row$columns))
}
cat(nrow(keys),"design term lists and",nrow(actual),"quarter decisions verified\n")
