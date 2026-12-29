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
out <- "29_normal_reference/tables"
logs <- file.path(reference,"../logs")
compare_tables("29no01_files",new("parmar_supplements.tsv"),old("parmar_supplements.tsv"),"path")
compare_tables("29no01_reagents",new("parmar_reagents.tsv"),old("parmar_reagents.tsv"),"target")
for (file in c("parmar_mask.tsv","parmar_8C.tsv.gz","parmar_9C.tsv.gz")) {
  current <- new(file)
  target <- old(file)
  current[,position:=.I]
  target[,position:=.I]
  values <- if (grepl("mask",file)) character() else setdiff(names(current),c("name","position"))
  # Excel to TSV and the text decoder can differ by a few
  # floating point units. Preserve order, names and missingness.
  compare_tables(paste0("29no01_",sub("[.].*","",file)),current,target,"position",values,1e-12,1e-14)
}
a <- new("mask_comparison.tsv")
initial <- readLines(file.path(logs,"parmar_figure.log"))
previous <- readLines(file.path(logs,"parmar_supp_checks.log"))
current <- readLines(file.path(logs,"parmar_supp_unique.log"))
fresh <- readLines("logs/chromatin/29no01.2.log")
stopifnot(any(grepl("AssertionError",initial)),any(grepl("Rows with and without whitespace removal 4 3",fresh)),
  any(grepl(sprintf("matching lab mask coordinates %d out of %d",a$original_matches,a$lab_rows),previous)),
  any(grepl(sprintf("matching unique mask coordinates %d of %d supplement and %d lab",a$distinct_matches,
      a$rows-a$duplicates,a$lab_rows-a$lab_duplicates),current)),any(grepl("Unnamed Excel row 53",fresh)))
for (field in c("me1_1","me1_2","mean")) {
  hits <- as.integer(sub(".* ","",grep(paste0("equal values ",field," "),current,value=TRUE)))
  stopifnot(length(hits)==2L,any(grepl(paste(field,"early and late equal-value rows",hits[1L],hits[2L]),fresh)))
}
# Models use 1e-8 from 29c13, exact signs, threshold decisions
# and measured/unmeasured totals for all 34 reported definitions.
compare_tables("29no02_thresholds",new("normal_twofold.tsv"),old("normal_twofold.tsv"),
        c("scale","group"),c("median","p10","p90"),1e-8,thresholds=list(median=c(-1,0,1)))

