# Compare every matrix with its indexed historical array. The first
# axis identifies a row of the accompanying key table. Preserve R's
# column-major order within each matrix when locating the largest error.
source("verification/external/nano_compare.R")
product_comparison <- function(values,ref,field,keys,atol=1e-8,rtol=5e-12) {
  first <- values[[1]]
  stopifnot(length(values)==nrow(keys),dim(ref)[1]==length(values),
      is.null(dim(first)) || identical(dim(first),dim(ref)[-1]))
  x <- t(vapply(values,as.numeric,numeric(length(first))))
  y <- matrix(ref,nrow=nrow(keys))
  stopifnot(identical(dim(x),dim(y)),all(is.finite(x)),all(is.finite(y)))
  error <- abs(x-y)
  bad <- error>atol+rtol*abs(y)
  worst <- arrayInd(which.max(error),dim(error))
  i <- worst[1]
  j <- worst[2]
  loc <- if (is.null(dim(first))) as.character(j) else paste(arrayInd(j,dim(first)),collapse=",")
  key <- paste(unlist(keys[i,],use.names=FALSE),collapse="|")
  data.frame(table="products",field,rows=length(error),missing=0L,changed=sum(error!=0),
       failed=sum(bad),max_abs=max(error),abs_limit=atol,rel_limit=rtol,at=paste0(key," [",loc,"]"),
       actual=as.character(x[i,j]),expected=as.character(y[i,j]))
}
