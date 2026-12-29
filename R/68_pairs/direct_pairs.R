# 68_pairs/direct_pairs.R
# Direct differences are in fractions until 68nd02. Dyad comparisons
# yield one pair per window. Strand comparisons yield one per strong CpG.
source("68_amount/split_contrasts.R")
pair_tables <- "68_pairs/tables"
fields <- setdiff(nano_metrics,"untyped")
pair_counts <- c("base_tiles","base_dyads","tiles","pairs","high_n","low_n",
  "H_greater","H_equal","H_less","T_greater","T_equal","T_less","both_Tpos","both_zero")
pair_features <- c("TM","A","E1","shifted_TM")
# Average the two strand rates at each site. Keep a window only if
# it includes a high and a low dyad. Intermediate scores have zero
# weight in the gap but remain in the original support count.
dyad_pairs <- function(x,plus,minus,g) {
  high <- x>=.5
  low <- x<= -.5
  joint <- cbind(score=x,(plus+minus)/2)
  size <- rowsum(cbind(high=as.integer(high),low=as.integer(low)),g,reorder=FALSE)
  ok <- size[,1]>0L & size[,2]>0L
  if (!any(ok)) return(NULL)
  average <- function(inside,n) rowsum(joint*inside,g,reorder=FALSE)[ok,,drop=FALSE]/n[ok]
  a <- average(high,size[,1])
  b <- average(low,size[,2])
  stopifnot(min(a[,1]-b[,1])>=1-1e-10)
  list(high=a[,-1,drop=FALSE],low=b[,-1,drop=FALSE],distance=a[,1]-b[,1],
       weights=rep(1,sum(ok)),tiles=sum(ok),high_n=sum(size[ok,1]),low_n=sum(size[ok,2]))
}
# Each site compares both strands of the same dyad. Orient the rates
# so high means greater preference, regardless of reference strand.
strand_pairs <- function(x,plus,minus,g) {
  strong <- which(abs(x)>=1)
  if (!length(strong)) return(NULL)
  rev <- x[strong]<0
  n <- rle(g[strong])$lengths
  a <- plus[strong,,drop=FALSE]
  b <- minus[strong,,drop=FALSE]
  a[rev,] <- minus[strong[rev],,drop=FALSE]
  b[rev,] <- plus[strong[rev],,drop=FALSE]
  list(high=a,low=b,distance=abs(x[strong]),weights=rep(1/n,n),tiles=length(n),
       high_n=length(strong),low_n=length(strong))
}
# Every pair has one vote for the sign counts. The rate comparisons
# use the window weights. Retain both-zero and one-sided-zero pairs
# for H per call and exclude them from the positive share comparison.
pair_totals <- function(pair,g) {
  a <- pair$high
  b <- pair$low
  w <- pair$weights
  at <- a[,"T"]
  bt <- b[,"T"]
  ah <- a[,"H"]
  bh <- b[,"H"]
  positive <- at>0 & bt>0
  amount <- (at-bt)*ratio_or_zero(ah+bh,at+bt)
  composition <- ah-bh-amount
  direct <- ratio_or_zero(2*at*bt,at+bt)*(ratio_or_zero(ah,at)-ratio_or_zero(bh,bt))
  stopifnot(max(abs(composition-direct))<1e-12,abs(sum(w)-pair$tiles)<1e-6)
  directions <- function(v) c(sum(v>1e-12),sum(abs(v)<=1e-12),sum(v< -1e-12))
  size <- c(1+sum(diff(g)!=0L),length(g),pair$tiles,nrow(a),pair$high_n,pair$low_n,
         directions(ah-bh),directions(at-bt),sum(positive),sum(at==0 & bt==0))
  names(size) <- pair_counts
  weighted <- function(x) sum(w*x)
  c(size,weight=sum(w),dx=weighted(pair$distance),shared_weight=sum(w[positive]),
    share_high=sum(w[positive]*(ah[positive]/at[positive])),
    share_low=sum(w[positive]*(bh[positive]/bt[positive])),
    composition=weighted(composition),amount=weighted(amount),
    setNames(colSums(w*a),paste0(fields,"_high")),setNames(colSums(w*b),paste0(fields,"_low")))
}
