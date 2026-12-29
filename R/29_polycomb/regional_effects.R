# 29_polycomb/regional_effects.R
# High and low weights sum separately to one. Each resample draws
# entire chromosomes, then renormalizes the two arms independently.
source("shared/formats.R")
source("29_polycomb/chromosome_draws.R")

probability_limits <- function(x) quantile(x,c(.025,.975),names=FALSE)
paired_limits <- function(difference) {
  if (length(difference)<2L) return(c(NA_real_,NA_real_))
  mean(difference)+c(-1,1)*qt(.975,length(difference)-1L)*sd(difference)/sqrt(length(difference))
}
welch_limits <- function(groups,signs) {
  n <- lengths(groups)
  if (min(n)<2L) return(c(NA_real_,NA_real_))
  estimate <- sum(vapply(groups,mean,0)*signs)
  variance <- vapply(groups,var,0)/n
  if (sum(variance)==0) return(c(NA_real_,NA_real_))
  df <- sum(variance)^2/sum(variance^2/(n-1L))
  estimate+c(-1,1)*qt(.975,df)*sqrt(sum(variance))
}
# For each library return the high-minus-low contrast in the
# specified units plus an equally wide chromosome-resampled matrix.
population_contrast <- function(signal,high,low,chrom,draws,statistic="difference",pseudo=.25) {
  stopifnot(nrow(signal)==length(high),length(high)==length(low),all(is.finite(signal)),
            max(abs(c(sum(high),sum(low))-1))<1e-8,all(high>=0),all(low>=0))
  base <- if (statistic=="meanlog") log2(signal+pseudo) else signal
  H <- base*high
  L <- base*low
  a <- colSums(H)
  b <- colSums(L)
  h <- chromosome_totals(H,chrom,draws)/as.vector(chromosome_totals(high,chrom,draws))
  l <- chromosome_totals(L,chrom,draws)/as.vector(chromosome_totals(low,chrom,draws))
  if (statistic=="ratio") return(list(value=log2(a/b),boot=log2(h/l)))
  stopifnot(statistic %in% c("meanlog","difference"))
  list(value=a-b,boot=h-l)
}

# Compute the paired interval if pairing is part of the design.
# An additional unpaired interval ignores numbering.
paired_effect <- function(value,boot=NULL) {
  n <- length(value)%/%2L
  stopifnot(length(value)==2L*n)
  a <- value[seq_len(n)]
  b <- value[n+seq_len(n)]
  ci <- paired_limits(b-a)
  u <- welch_limits(list(a,b),c(-1,1))
  result <- data.table(n_per_group=n,estimate=mean(b-a),low=ci[1],high=ci[2],unpaired_low=u[1],
       unpaired_high=u[2],ctrl=mean(a),mut=mean(b),min_cross=min(b)-max(a),max_cross=max(b)-min(a))
  if (!is.null(boot)) {
    delta <- rowMeans(boot[,n+seq_len(n),drop=FALSE]-boot[,seq_len(n),drop=FALSE])
    stopifnot(all(is.finite(delta)))
    bounds <- probability_limits(delta)
    result[,chr_low:=bounds[1L]]
    result[,chr_high:=bounds[2L]]
  }
  result
}
