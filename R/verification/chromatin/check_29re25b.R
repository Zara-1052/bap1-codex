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
out <- "29_residue/historical"
versions <- list(closeout="earlier/closeout/plot_residue.py",middle="earlier/three_marks/plot_residue.py",
       revised="code/plot_residue.py")
logs <- c("three_mark_figure.log","three_mark_figure_fixed.log","three_mark_layout.log")
for (i in 1:3) {
  path <- file.path(reference,"..",versions[[i]])
  log <- readLines(file.path(reference,"../logs",logs[i]))
  id <- digest::digest(file=path,algo="sha256")
  stopifnot(any(startsWith(log,id)))
  if (i==1L) {
    mean <- new("mean_impact.tsv")
    stopifnot(any(grepl(sprintf("%.8f",mean$discrepancy[1L]),log,fixed=TRUE)),
              any(grepl(sprintf("%.6f",mean$raw_difference[1L]),log,fixed=TRUE)),
              any(grepl(sprintf("%.6f",mean$adjusted_difference[1L]),log,fixed=TRUE)),
              startsWith(tail(log,1L),"exit 1"))
  } else stopifnot(startsWith(tail(log,1L),"exit 0"))
  cat(names(versions)[i],id,tail(log,1L),"\n")
}
prior <- system2("pdftotext",c(file.path(out,"three_marks.pdf"),"-"),stdout=TRUE)
stopifnot(any(grepl("Age difference",prior,fixed=TRUE)))
cat("The first discrepancy and both adjusted versions are accounted for.\n")
