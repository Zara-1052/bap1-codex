# Check design signatures and keys exactly. Allow 1e-11 per weight for
# Cholesky, summation order and the softmax. Use 1e-8 for outcomes and
# ESS, which can aggregate thousands of weights. Both limits are below
# the solver's 1e-7 gradient target. Use an additional 5.01e-11
# relative only on measurements printed as %.11g by the review.
source("verification/core/compare.R")
source("84_spatial_recount/refitted_effects.R")
data.table::setDTthreads(1L)
old <- "../reviews/synthesis_recount/results"
replay <- "verification/external/iterations/84/fits"
capture <- function(version,stem) read_parquet(file.path(replay,version,paste0(stem,".parquet")))
fit_tests <- function(name,version) {
  got <- read_tsv(file.path(fit_directory,paste0(name,"_inputs.tsv")))
  x <- readRDS(file.path(fit_directory,paste0(name,"_weights.rds")))
  y <- capture(version,"weights")
  ref <- capture(version,"inputs")
  stopifnot(all(got$gradient<1e-7),all(got$n==tabulate(x$fit+1L)),!anyDuplicated(x[c("fit","row")]))
  stopifnot(all((x$w>0)==(y$w>0)))
  cat(name,"max gradient",max(got$gradient),"max steps",max(got$updates),
      "max weight error",max(abs(x$w-y$w)),"\n")
  list(compare_tables(got[names(ref)],ref,"input matrices"),
       compare_tables(x,y,"individual weights",NULL,"w",1e-11))
}
result_tests <- function(name,versions,keys,exact=character()) {
  file <- paste0(name,if (name=="refits") ".tsv.gz" else ".tsv")
  x <- read_tsv(file.path(audit_tables,file))
  stopifnot(!anyDuplicated(x[keys]))
  fields <- setdiff(names(x),c(keys,exact))
  tests <- lapply(versions,function(v) {
    y <- capture(v,name)
    id <- match(do.call(paste,x[keys]),do.call(paste,y[keys]))
    x1 <- as.matrix(x[fields])
    y1 <- as.matrix(y[id,fields])
    affected <- which(sign(x1)!=sign(y1),arr.ind=TRUE)
    if (nrow(affected)) {
      print(data.frame(x[affected[,1],keys],field=fields[affected[,2]],value=x1[affected],old=y1[affected]))
      stop("Sign change in ",v," ",name)
    }
    compare_tables(x,y,paste(v,name),keys,fields,1e-8)
  })
  c(tests,list(compare_tables(x,file.path(old,file),paste("printed",name),keys,fields,1e-8,5.01e-11)))
}
