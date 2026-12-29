source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
study <- "../reviews/strand_biology"
tables <- "54_biochemical_review/tables"
checks <- "verification/chromatin/fields"
read_tsv <- function(path, name, classes=NA) {
  f <- file.path(path,name)
  as.data.table(read.delim(f,check.names=FALSE,na.strings=c("NA",""),colClasses=classes))
}
prior <- function(name,...) read_tsv(study,name,...)
fresh <- function(name,...) read_tsv(tables,name,...)

# Compare every membership, version and fingerprint, including printed
# decimal release labels. Original blank fields are missing identifiers.
for (file in c("tet_files","hairpin_files","endpoints")) {
  path <- paste0(file,".tsv")
  new <- fresh(path, classes="character")
  old <- prior(path, classes="character")
  stopifnot(identical(new$url,old$url))
  compare_tables(paste0("54b01_",file),new,old,"url")
}
endpoint_metadata <- fresh("endpoints.tsv")
stopifnot(nrow(fresh("deposit_choices.tsv"))==271L,
          nrow(fresh("other_wgbs.tsv"))==121L,
          all(endpoint_metadata[assay!="reference",.N,by=.(assay,hour)]$N==3L))
print(endpoint_metadata[,.(files=.N,bytes=sum(bytes)),by=assay])
control_log <- readLines(file.path(study,"get_hairpin.log"))
ix <- grep("^Read lengths",control_log)
parts <- strsplit(gsub("[^0-9 ]","",sub("^Read lengths ","",control_log[ix]))," ")
expected <- data.table(file=vapply(strsplit(control_log[ix-1L]," "),"[","",2L),
    bases=as.integer(vapply(parts,"[","",1L)), reads=as.integer(vapply(parts,"[","",2L)))
compare_tables("54b01_lengths",fresh("hairpin_lengths.tsv"),expected,c("file","bases"))
# Initial urllib access stopped before file selection. Check the archived
# failure and ensure that the replacement retained every selection.
get <- function(name) readLines(file.path(study,name))
initial <- get("get_tet.log")
retries <- grep("^Failed .*HTTP Error 403: Forbidden$",initial,value=TRUE)
selection <- function(name) {
  lines <- get(name)
  lines[grep("^selected = ",lines):length(lines)]
}
stopifnot(length(retries)==3L,length(unique(retries))==1L,
          identical(selection("get_tet.py"),selection("get_tet_initial.py")))
tet <- fresh("tet_files.tsv")
retry <- get("get_tet_retry.log")
stopifnot(identical(grep("^[0-9]+ ",retry,value=TRUE),
                    with(tet,paste(id,stored_as,bytes,sha256))))
cat("Three identical HTTP failures. All subsequent file records agree.\n")
print(sessionInfo())
