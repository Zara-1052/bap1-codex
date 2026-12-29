# Original source and comparison helpers for chapter 67.
source("verification/rna/check_table.R")
source("shared/precision.R")
audit <- "../reviews/opus_audit/snp_blocks"
reference67 <- file.path(audit,"results")
review67 <- file.path(audit,"verify/results")
current67 <- "67_snp_blocks/tables"
read67 <- function(name,path=current67) {
  read.delim(file.path(path,name),na.strings=c("NA",""),check.names=FALSE)
}
display67 <- function(x,digits=4L) {
  for (field in names(x)[vapply(x,is.double,TRUE)]) {
    value <- x[[field]]
    valid <- is.finite(value)
    value[valid] <- as.numeric(sprintf(paste0("%.",digits,"g"),value[valid]))
    x[[field]] <- value
  }
  x
}
release67 <- function(name,x,path=reference67,key=NULL,digits=4L) {
  target <- read67(name,path)
  if (!is.null(digits)) x <- display67(x,digits)
  compare_sheet(x,target,name,key=key,atol=0,rtol=0)
}
