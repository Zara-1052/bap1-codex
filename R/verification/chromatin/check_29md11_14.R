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
out <- "29_me1_design/tables"
for (region in c("coding","ref_raw")) {
  prefix <- paste0("me1_",region,"_")
  name <- paste0(prefix,"agreement.tsv")
  cols <- names(old(name))
  compare_tables(paste0("29md11_",region),new(name),old(name),c("scope","first","second"),
         cols[match("median_first",cols):length(cols)],1e-9)
  name <- paste0(prefix,"validation.tsv")
  compare_tables(paste0("29md11_",region,"_valid"),new(name),old(name),
      c("scope","norm","source","direction","target"),"median_signed",1e-10)
  name <- paste0(prefix,"directions.tsv")
  current <- new(name)
  source <- old(name)
  compare_tables(paste0("29md12_",region),current,source,
       c("scope","definition","scale","source","direction"),grep("_median$",names(source),value=TRUE),1e-10)
  before <- new(paste0(prefix,"directions_without_ties.tsv"))
  fields <- grep("_(positive|negative)$",names(before),value=TRUE)
  stopifnot(all(as.matrix(before[,..fields])==as.matrix(current[,..fields])))
}
name <- "me1_omission_summary.tsv"
compare_tables("29md13_omit",new(name),old(name),c("norm","direction","omitted"),c("median_abs_shift","p95_abs_shift"),1e-10)
name <- "me1_omission_sites.tsv.gz"
compare_tables("29md13_selected",new(name),old(name),c("norm","id"),
    c("main","q","maximum_change","minimum","maximum"),1e-10,thresholds=list(main=0,q=.05))
log <- readLines("logs/chromatin/replay_29md_earlier.5.log")
stopifnot(any(grepl("Mismatched elements: 1 / 17936",log,fixed=TRUE)),
    any(grepl("'method' and 'int'",log,fixed=TRUE)),any(grepl("'PosixPath' and 'str'",log,fixed=TRUE)))
ties <- new("direction_ties.tsv")
print(ties[,.(n=.N,failed=sum(failed_initial_check),max_abs=max(abs(raw))),by=.(scope,scale,position)])
stopifnot(ties[scope=="coding" & position=="P63" & failed_initial_check==TRUE,.N]==1L)
# Recover each logged DiffBind function and statement using the
# historical deparse width and exact line numbers in the lab library.
source <- "../investigations/polycomb/logs"
internal <- readLines(file.path(source,"dba_internal.log"))
selection <- readLines(file.path(source,"dba_software_checks.log"))
stopifnot(any(grepl("DiffBind 3.16.0",selection,fixed=TRUE)),new("diffbind_version.tsv")$version=="3.16.0")
constants <- new("diffbind_constants.tsv")
for (i in seq_len(nrow(constants)))
  stopifnot(any(grepl(paste(constants$name[i],constants$value[i]),internal,fixed=TRUE)))
for (scope in c("setup","threshold","selected","expression")) {
  rows <- new("diffbind_statements.tsv")[get("scope")==get("scope",envir=.GlobalEnv)]
  text <- if (scope %in% c("setup","threshold")) internal else selection
  section <- if (scope=="setup") grep("^Definitions used",text) else
     if (scope=="threshold") grep("^Objects with a numeric",text) else
       if (scope=="selected") grep("^Function ",text)[1L] else grep("^Possible expression",text)
  text <- text[section:length(text)]
  if (scope=="selected") {
    fn <- sub("^Function +([^ ]+) *$","\\1",text)
    block <- cumsum(grepl("^Function ",text))
    printed <- paste(fn[grepl("^Function ",text)][block],text)
  } else if (scope=="setup") {
    header <- grepl("^ +[^ ]+ relevant statements",text)
    fn <- sub("^ +([^ ]+) relevant statements.*","\\1",text[header])
    printed <- paste(c("",fn)[1L+cumsum(header)],text)
  } else printed <- text
  region <- sub(" $","",printed)
  hashes <- vapply(region,digest::digest,"",serialize=FALSE,algo="sha256")
  # Hash the actual old output record text after stripping only
  # its function and line-number prefix and cat()'s trailing space.
  keys <- paste(rows$name,rows$line)
  match_line <- match(keys,sub("^([^ ]+ [0-9]+) .*","\\1",region))
  selected <- sub("^[^ ]+ [0-9]+ ","",region[match_line])
  recovered <- unname(vapply(selected,digest::digest,"",serialize=FALSE,algo="sha256"))
  bad <- which(is.na(match_line) | recovered!=rows$sha256)
  cat(scope,nrow(rows),"statement comparisons,",length(bad),"unmatched\n")
  if (length(bad)) {
    print(head(rows[bad]))
    stop("DiffBind statement mismatch")
  }
}
cat("Verified both date models and historical package excerpts.\n")
