# verification/chromatin/compare_printed.R
# Compare printed values at the source's exact output format. Specify
# which columns were actually formatted as floats. Do not round counts
# that were printed as integers. Keep the unrounded differences as well.
source("verification/chromatin/compare_tables.R")
compare_printed <- function(id,x,reference,key,format,quantities=NULL,exact=character(),allow_error=0) {
  y <- if (is.character(reference)) fread(reference,na.strings=c("","NA"),integer64="double") else copy(reference)
  x <- copy(x)
  if (is.null(quantities)) {
    quantities <- setdiff(names(y)[vapply(y,is.numeric,TRUE)],c(key,exact))
  }
  if(!setequal(names(x),names(y))) {
    print(list(extra=setdiff(names(x),names(y)),missing=setdiff(names(y),names(x))))
    stop("Field names for ",id)
  }
  setorderv(x,key)
  setorderv(y,key)
  before <- rbindlist(lapply(quantities,function(q) {
    a <- as.numeric(x[[q]])
    b <- as.numeric(y[[q]])
    error <- abs(a-b)
    error[!is.finite(error)] <- 0
    worst <- which.max(error)
    data.table(field=q,format=format,max_abs=max(error),record=paste(as.character(x[worst,..key]),collapse="|"),
               unrounded=a[worst],archived=b[worst],sign_changes=sum(sign(a)!=sign(b),na.rm=TRUE))
  }))
  fwrite(before,file.path("verification/chromatin/fields",paste0(id,"_unrounded.tsv")),sep="\t")
  round_field <- function(z) {
    v <- rep(NA_real_,length(z))
    v[!is.na(z)] <- as.numeric(sprintf(format,as.numeric(z[!is.na(z)])))
    v[is.na(z)] <- NA_real_
    v
  }
  x[,(quantities):=lapply(.SD,round_field),.SDcols=quantities]
  compare_tables(id,x,y,key,if(allow_error>0)quantities else character(),atol=allow_error)
}
