# Independent checks against the original integrated review and isolated
# replay. Every digest is column-major little-endian uint-sized i4 or f8.
source("verification/rna/mixture_tables.R")
source("62_mixture_critique/pool_strands.R")
reference <- "../reviews/integrated"
replay <- Sys.getenv("DNA_REPLAY","verification/rna/iterations/62_integrated")
digests <- read62("digests.tsv",replay)
model_reference <- read_npz(file.path(replay,"models.npz"))
products <- Sys.getenv("INTEGRATED_AUDIT","verification/rna")
dir.create(products,recursive=TRUE,showWarnings=FALSE)
digest_record <- function(label,field,x,integer=TRUE) {
  if (integer) {
    stopifnot(!anyNA(x),all(x==as.integer(x)))
    raw <- writeBin(as.integer(x),raw(),size=4L,endian="little")
  } else {
    y <- as.numeric(x)
    y[is.na(y)] <- -9.22e30
    y[y==0] <- 0
    raw <- writeBin(y,raw(),size=8L,endian="little")
  }
  data.frame(comparison=label,field,n=length(x),sha256=digest::digest(raw,algo="sha256",serialize=FALSE))
}
check_digests <- function(observed,expected,path) {
  key <- c("comparison","field")
  stopifnot(!anyDuplicated(observed[key]),!anyDuplicated(expected[key]))
  results <- merge(observed,expected,by=key,all=TRUE,suffixes=c("","_reference"))
  results$pass <- with(results,n==n_reference & sha256==sha256_reference)
  write_precise(results,file.path(products,path))
  print(table(results$pass,useNA="always"))
  if (!isTRUE(all(results$pass))) {
    print(head(results[is.na(results$pass) | !results$pass,]))
    stop("Digest mismatch ",path)
  }
  cat(nrow(results),"checks of",sum(results$n),"values in",path,"\n")
}
check_matrix <- function(label,observed,expected=model_reference[[label]],tol=1e-9) {
  stopifnot(identical(dim(observed),dim(expected)),all(is.finite(observed)),all(is.finite(expected)))
  d <- abs(observed-expected)
  ij <- which.max(d)
  rc <- arrayInd(ij,dim(observed))
  data.frame(comparison=label,n=length(d),different=sum(d>0),max_abs=max(d),row=rc[1],column=rc[2],
             observed=observed[ij],expected=expected[ij],sign_changes=sum(sign(observed)!=sign(expected)),
             threshold=tol,pass=all(d<=tol*(1+abs(expected))) & all(sign(observed)==sign(expected)))
}
check_matrices <- function(checks,name) {
  results <- do.call(rbind,checks)
  write_precise(results,file.path(products,name))
  print(results[which.max(results$max_abs),])
  if (any(!results$pass)) {
    print(head(results[!results$pass,]))
    stop("Check ",name)
  }
  cat(nrow(results),"matrices,",sum(results$n),"coefficients or design entries in",name,"\n")
}
integrated_table <- function(name,key,observed=read62(name),fitted=FALSE,raw=TRUE,exact=character()) {
  expected <- if (raw) read62(paste0("raw_",name),replay) else read62(name,reference)
  compare_sheet(observed,expected,paste(if(raw) "unrounded" else "archive",name),key=key,
      exact=exact,signed=setdiff(names(expected),key),hits=character(),
      atol=if (fitted) 1e-9 else 1e-12,rtol=if (fitted) 1e-9 else if(raw) 1e-12 else 5.01e-11)
}
