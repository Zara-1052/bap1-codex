# Verification only. Apply each historical wire format to new measurements
# before testing final displays. Unrounded evidence has separate checks.
source("65_methylation_context/context_inputs.R")
source("verification/rna/check_table.R")
old4 <- "../reviews/opus_audit/meth_result4/results"
verify4 <- "../reviews/opus_audit/meth_result4/verify/results"
capture4 <- Sys.getenv("METH4_REPLAY","verification/rna/iterations/65_context")
audit4 <- Sys.getenv("METH4_PROOF","verification/rna")
dir.create(audit4,recursive=TRUE,showWarnings=FALSE)
read4 <- function(file,dir=tables) {
  path <- file.path(dir,file)
  if (endsWith(file,".rds")) return(readRDS(path))
  if (endsWith(file,".parquet")) return(read_parquet(path))
  x <- read.delim(path,comment.char="",check.names=FALSE,na.strings=c("NA","","nan"))
  for (field in names(x)) {
    if (is.character(x[[field]]) && all(x[[field]] %in% c("False","True",NA)))
      x[[field]] <- as.logical(x[[field]])
  }
  x
}
print_fields <- function(z,digits,fields=names(z)[vapply(z,is.double,TRUE)]) {
  for (field in fields) {
    i <- !is.na(z[[field]])
    z[[field]][i] <- as.numeric(sprintf(paste0("%.",digits,"g"),z[[field]][i]))
  }
  z
}
check4 <- function(file,current=read4(file),old=if(startsWith(file,"v")) verify4 else old4,
                   key=NULL,atol=1e-12,rtol=1e-12,exact=character(),signed=c("beta","delta_pp","delta"),
                   hits=c("p.adjust","q"),expected=read4(file,old)) {
  compare_sheet(current,expected,file,key,exact,atol,rtol,hits,signed)
}
finish4 <- function(checks,step) {
  records <- as.data.frame(data.table::rbindlist(checks,use.names=TRUE,fill=TRUE))
  write_checks(records,file.path(audit4,paste0("65m",step,".tsv")))
}
# Compare all finite entries and missingness. Keep one worst entry
# per component. Require either exact bits or a stated numerical bound.
part4 <- function(name,a,b,tol=0,relative=FALSE,sign_test=FALSE,cut=NULL) {
  stopifnot(length(a)==length(b),identical(dim(a),dim(b)))
  if (is.character(a) || is.character(b)) {
    a <- as.character(a)
    b <- as.character(b)
    error <- as.numeric(!is.na(a) & !is.na(b) & a!=b)
  } else {
    a <- as.numeric(a)
    b <- as.numeric(b)
    error <- abs(a-b)
  }
  missing <- is.na(a)!=is.na(b)
  error[is.na(error)] <- 0
  max_error <- max(c(0,error))
  limit <- rep(tol,length(a))
  if (!is.character(a) && tol>0) limit <- tol*(as.numeric(!relative)+abs(b))
  outside <- !is.na(a) & !is.na(b) & error>limit
  decision <- rep(FALSE,length(a))
  if (sign_test) decision <- sign(a)!=sign(b)
  for (threshold in cut) decision <- decision | (a<threshold)!=(b<threshold)
  decision[is.na(decision)] <- FALSE
  defect <- missing | outside | decision
  i <- if(any(defect)) which(defect)[1] else if(any(error>0)) which.max(error) else NA_integer_
  data.frame(component=name,entries=length(a),different=sum(error>0),missing=sum(missing),
    max_abs=max_error,outside=sum(outside),decision=sum(decision),example=i,
    current=as.character(a[i]),reference=as.character(b[i]),pass=!any(defect))
}
save4 <- function(checks,step) {
  records <- as.data.frame(data.table::rbindlist(checks,use.names=TRUE))
  write_precise(records,file.path(audit4,paste0("65m",step,".tsv")))
  cat(nrow(records),"component checks,",sum(records$entries),"values, maximum difference",max(records$max_abs),"\n")
  print(table(records$pass))
  if (any(!records$pass)) {
    print(head(records[!records$pass,],12))
    stop("Inspect 65m",step,".tsv")
  }
}
