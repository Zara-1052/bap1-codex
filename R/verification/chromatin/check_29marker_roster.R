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
# The shell's embedded Python calls roster() and prints this
# six-field identity, excluding no extra library in the shell.
key <- record(study_tables,"libraries.tsv",chars="collection")
out <- "29_me1_prediction/tables"
marks <- c("ac","ub","me1","normal","k4")
rows <- list()
fields <- c("key","label","age","sex","collection","condition")
for (mark in marks) {
  original <- if (mark=="ub") Sys.getenv("BAP1_UB_REPLAY") else reference
  name <- paste0("coding_",mark,"_libraries.tsv")
  recorded <- record(original,name,chars="collection")
  x <- key[assay==mark]
  compare_tables(paste0("29_marker_roster_",mark),x[,..fields],recorded[,..fields],"key")
  stopifnot(identical(x$key,recorded$key))
  z <- record(coding_path(mark),name,chars="collection")
  stopifnot(identical(z$key,x$key),all(z$sha256==recorded$sha256))
  if (mark!="k4") {
    samples <- new(paste0("paper_site_samples_",mark,".tsv.gz"))
    stopifnot(setequal(samples$sample,x$key))
  } else stopifnot(sum(x$condition=="ctrl")==4L,sum(x$condition=="mut")==3L)
  rows[[mark]] <- x[,..fields]
}
results <- rbindlist(rows,idcol="mark")
write_precise(results,"verification/chromatin/29_marker_rosters.tsv")
old <- readLines("../investigations/polycomb/earlier/marker_priority/marker_stages.sh")
now <- readLines("../investigations/polycomb/code/marker_stages.sh")
stopifnot(identical(old,sub('nice -n "${POLYCOMB_NICE:-12}"','nice -n 12',now,fixed=TRUE)))
print(results[,.N,by=.(mark,condition)])
cat("All 41 library identities and the scheduling-only edit verified.\n")
