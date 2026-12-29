# 29_shipman/nearby_recovery.R
# The original input profiles have single-precision 1 kb heights.
# Reproduce addition in the stored order for a row of 10 or 11 values.
# Eight entries are paired first, then the remaining columns are added.
source("shared/measurements.R")
small_mean <- function(x) {
  stopifnot(ncol(x) %in% 10:11)
  a <- float32(float32(x[,1L]+x[,2L])+float32(x[,3L]+x[,4L]))
  b <- float32(float32(x[,5L]+x[,6L])+float32(x[,7L]+x[,8L]))
  total <- float32(a+b)
  for (j in 9:ncol(x)) total <- float32(total+x[,j])
  float32(total/ncol(x))
}

# Return each center's mean over up to five valid bins on each side.
# The center itself is always excluded. No borrowing across chromosomes.
# Full-precision prefix sums are the corrected calculation. The historical
# comparison reproduced a failed numerical check at single precision.
nearby_signal <- function(x,grid,single=FALSE) {
  stopifnot(nrow(x)==nrow(grid))
  np <- reticulate::import("numpy",convert=FALSE)
  result <- matrix(NA_real_,nrow(x),ncol(x),dimnames=dimnames(x))
  available <- integer(nrow(x))
  diagnostics <- list()
  for (chr in unique(grid$chrom)) {
    ids <- which(grid$chrom==chr)
    n <- length(ids)
    position <- seq_len(n)
    allowed <- grid$valid[ids]
    first <- pmax(1L,position-5L)
    last <- pmin(n,position+5L)
    support <- c(0L,cumsum(allowed))
    number <- support[last+1L]-support[first]-allowed
    available[ids] <- number
    y <- x[ids,,drop=FALSE]
    weighted <- y
    weighted[!allowed,] <- 0
    dtype <- if (single) "float32" else "float64"
    running <- reticulate::py_to_r(np$cumsum(weighted,axis=0L,dtype=dtype))
    integral <- rbind(rep(0,ncol(y)),running)
    total <- integral[last+1L,,drop=FALSE]-integral[first,,drop=FALSE]-weighted
    values <- total/pmax(number,1L)
    values[number<6L,] <- NA_real_
    result[ids,] <- values
    for (j in c(6L,n%/%2L+1L,n-5L)) {
      select <- which(abs(position-j)<=5L & position!=j & allowed)
      stopifnot(length(select)==number[j])
      if (number[j]<6L) next
      if (single) {
        # Direct check in the earlier source also averaged float32 rows.
        z <- rep(0,ncol(y))
        for (row in select) z <- float32(z+y[row,])
        direct <- float32(z/number[j])
      } else direct <- colMeans(y[select,,drop=FALSE])
      diff <- abs(values[j,]-direct)
      diagnostics[[paste(chr,j)]] <- data.table(chrom=chr,center0=j-1L,
          start=grid$start[ids[j]],library=colnames(x),n=number[j],
          accumulated=values[j,],direct,error=diff,pass=diff<=1e-7+1e-7*abs(direct))
    }
  }
  list(mean=result,support=available,checks=rbindlist(diagnostics))
}
