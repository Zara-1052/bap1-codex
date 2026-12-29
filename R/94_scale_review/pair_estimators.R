# 94_scale_review/pair_estimators.R
# Unweighted inclusive quantiles and rank-trimmed precision weighting
# answer slightly different questions about one pair of count vectors.
# Return the selected positions as well as the log2 multiplier.
estimate_pair <- function(a,b,Na,Nb,trim="quantile",weighted=FALSE) {
  ids <- which(a>0L & b>0L)
  A <- as.numeric(a[ids])
  B <- as.numeric(b[ids])
  M <- log2((A/Na)/(B/Nb))
  if (trim=="quantile") {
    average <- .5*log2((A/Na)*(B/Nb))
    l <- quantile(M,c(.30,.70),names=FALSE)
    u <- quantile(average,c(.05,.95),names=FALSE)
    keep <- M>=l[1] & M<=l[2] & average>=u[1] & average<=u[2]
  } else {
    average <- .5*(log2(A/Na)+log2(B/Nb))
    # EdgeR removes non-finite ratios before trimming. These counts
    # are positive and stay above the package's default A cutoff.
    stopifnot(all(is.finite(M)),all(average> -1e10))
    if (max(abs(M))<1e-6) return(list(log_factor=0,retained=integer(),identical=TRUE))
    rank_keep <- function(x,p) {
      minimum <- floor(length(x)*p)+1
      r <- rank(x,ties.method="average")
      r>=minimum & r<=length(x)+1-minimum
    }
    keep <- rank_keep(M,.30) & rank_keep(average,.05)
  }
  variance <- (Na-A)/Na/A+(Nb-B)/Nb/B
  value <- if (weighted) sum(M[keep]/variance[keep])/sum(1/variance[keep]) else mean(M[keep])
  list(log_factor=value,retained=ids[keep],identical=FALSE)
}
# Match the common reference used by edgeR after excluding rows that
# are zero across every sample. This changes the comparison population.
common_tmm <- function(x,depth) {
  used <- rowSums(x)>0L
  z <- x[used,,drop=FALSE]
  quartile <- apply(z,2,quantile,probs=.75,names=FALSE)/depth
  reference <- if (median(quartile)<1e-20) which.max(colSums(sqrt(z))) else
                 which.min(abs(quartile-mean(quartile)))
  factors <- lapply(seq_along(depth),function(i)
            estimate_pair(z[,i],z[,reference],depth[i],depth[reference],"rank",TRUE))
  raw <- 2^vapply(factors,"[[",numeric(1),"log_factor")
  multiplier <- -log2(raw/exp(mean(log(raw))))
  selected <- lapply(factors,function(f) which(used)[f$retained])
  names(selected) <- names(multiplier) <- colnames(x)
  list(reference=colnames(x)[reference],multiplier=multiplier,selected=selected)
}
