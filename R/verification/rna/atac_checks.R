# Shared input locations and key-preserving table reader for chapter 64 checks.
source("verification/rna/check_table.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
study64 <- "../reviews/opus_audit/atac_counts"
audit64 <- file.path(study64,"results")
verify64 <- file.path(study64,"verify/results")
tables64 <- "64_atac/tables"
fc64 <- "64_atac/featurecounts"
read64 <- function(name,root=tables64,skip=0L) {
  data.table::fread(file.path(root,name),data.table=FALSE,check.names=FALSE,
                    skip=skip,na.strings=c("NA",""),nThread=1L)
}
compare64 <- function(name,root=audit64,current=tables64,label=name,key=NULL,skip=0L,
                    atol=1e-12,rtol=1e-12) {
  x <- read64(name,current,skip)
  y <- read64(name,root,skip)
  compare_sheet(x,y,label,key=key,atol=atol,rtol=rtol)
}
