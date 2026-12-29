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
# Every fitted output and diagnostic should be byte-identical in
# the original mariner version of edgeR. Replay the original fits
# from the supplied counts in a private copy and retain only input
# and numerical comparisons. Disable both original write functions.
suppressPackageStartupMessages(library(edgeR))
out <- "29_raw/tables/precision"
source_file <- "../investigations/polycomb/code/precision_models.R"
tmp <- tempfile("me3_source_",fileext=".R")
stopifnot(file.copy(source_file,tmp))
message("Original code ",digest::digest(file=tmp,algo="sha256"))
release <- new.env(parent=globalenv())
release$root <- reference
release$storage <- file.path(retained,"raw_models")
allow <- c("readtab","rawdata","get_samples","normalize","design_for","adjust","probes",
           "changes","levels_vs_reference","run","age_interaction")
for (expr in parse(tmp)) {
  if (is.call(expr) && identical(expr[[1L]],as.name("<-")) &&
      as.character(expr[[2L]]) %in% allow) eval(expr,envir=release)
}
stopifnot(all(allow %in% ls(release)))
# Capture the exact design, library exposure, eligible rows and
# benchmark expectation when each fitted table leaves the function.
capture <- function(target,fields) {
  syntax <- body(target)
  last <- length(syntax)
  statement <- syntax[[last]]
  syntax[[last]] <- substitute(c(expression,list(inputs=mget(keys,envir=environment()))),
                             list(expression=statement,keys=fields))
  body(target) <- syntax
  target
}
release$changes <- capture(release$changes,c("x","lib","keep"))
release$levels_vs_reference <- capture(release$levels_vs_reference,c("x","expected","keep","lr"))
release$save_tab <- function(...) invisible(NULL)
log <- new.env(parent=emptyenv())
log$records <- list()
same <- function(a,b,where) {
  if (!identical(as.vector(a),as.vector(b))) {
    if (is.numeric(a) && is.numeric(b) && all(a==b,na.rm=TRUE) && identical(is.na(a),is.na(b))) return(TRUE)
    if (length(a)==length(b)) {
      i <- which(xor(is.na(a),is.na(b)) | a!=b)[1L]
      cat(where,"first disagreement at",i,"R",a[i],"source",b[i],"\n")
    }
    stop("Difference at ",where)
  }
  TRUE
}
release$save_fits <- function(fits,name) {
  latest <- readRDS(file.path(out,paste0(name,".rds")))
  stopifnot(length(fits)==length(latest))
  for (suffix in c(".tsv.gz","_qc.tsv")) {
    path <- paste0(name,suffix)
    hashes <- vapply(file.path(c(reference,out),path),function(x)digest::digest(file=x,algo="sha256"),"")
    cat(path,hashes,"\n")
    stopifnot(hashes[1L]==hashes[2L])
  }
  for (i in seq_along(fits)) {
    before <- fits[[i]]
    after <- latest[[i]]
    header <- paste(name,i)
    stopifnot(identical(dimnames(before$inputs$x),dimnames(after$design)))
    same(before$inputs$x,after$design,header)
    if (is.null(before$inputs$lib)) {
      same(before$inputs$expected,after$expected,header)
      same(before$inputs$lr,after$likelihood_ratio,header)
    } else same(before$inputs$lib,after$exposure,header)
    expected_omissions <- names(before$inputs$keep)[!before$inputs$keep]
    same(expected_omissions,after$excluded,paste(header,"omissions"))
    stopifnot(identical(names(before$tab),names(after$table)),identical(names(before$info),names(after$qc)))
    for (field in names(after$table)) same(before$tab[[field]],after$table[[field]],paste(header,field))
    for (field in names(after$qc)) same(before$info[[field]],after$qc[[field]],paste(header,field))
    log$records[[length(log$records)+1L]] <- data.table(release=name,fit=i,rows=nrow(after$table),
            excluded=length(after$excluded),terms=ncol(after$design),max_error=0)
  }
}
for (mode in c("early","adult","interaction")) {
  set.seed(343719L)
  if (mode=="interaction") release$age_interaction() else release$run(mode)
}
trace <- rbindlist(log$records)
print(trace[,.(fits=.N,rows=sum(rows),excluded=sum(excluded),max_error=max(max_error)),by=release])
write_precise(trace,"verification/chromatin/fields/29r13_15_replay.tsv")
