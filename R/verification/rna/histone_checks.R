# Reusable table readers and reference folders for histone verification.
source("verification/rna/check_table.R")
source("shared/precision.R")
source("65_histones/01_runs/report_reader.R")
data.table::setDTthreads(1L)
dpa65 <- "../reviews/opus_audit/diffbind_runs"
original65 <- file.path(dpa65,"results")
review65 <- file.path(dpa65,"verify/results")
runs65 <- "65_histones/01_runs"
early65 <- file.path(runs65,"early_ub")
tables65 <- file.path(runs65,"tables")
read65 <- function(file,folder=tables65) {
  path <- file.path(folder,file)
  if (endsWith(file,".gz") && !requireNamespace("R.utils",quietly=TRUE))
    return(read.delim(path,check.names=FALSE,na.strings=c("","NA")))
  data.table::fread(path,sep="\t",check.names=FALSE,nThread=1L,data.table=FALSE,na.strings=c("","NA"))
}
sort65 <- function(x,columns) x[do.call(order,c(x[columns],list(method="radix"))),,drop=FALSE]
round65 <- function(d,fields,places) {
  for (name in fields) d[[name]] <- round(d[[name]],places)
  d
}
