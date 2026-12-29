# 26_background/audit_regions.R
# The independent reconstruction numbered classes in the reverse order
# to 22a. Preserve that key for the sparse counts. Number PC1 bins from
# one, reserving zero for positions without a measurement.
review_classes <- c("unreadable","me3_only","bivalent","active","ub_other",
                    "flank","quiet_genic","quiet_inter")
review_distances <- c("inside","0-5kb","5-10kb","10-20kb","20-50kb",
                      "50-100kb","100-200kb","200-500kb",">500kb")
# This storage key can be decoded without knowing which cells contain
# fragments. The extra columns in the R table keep exact distinctions
# near gaps and distance boundaries that affect later comparisons.
review_key <- function(pc,cls,ovl,db,ac,acpk) {
  ((((pc*8L+cls)*4L+ovl)*9L+db)*2L+ac)*4L+acpk
}
unpack_key <- function(key) {
  data.table(pc=key%/%2304L,cls=key%/%288L%%8L,ovl=key%/%72L%%4L,
             db=key%/%8L%%9L,ac=key%/%4L%%2L,acpk=key%%4L)
}

# A control interval labels a bin when they share a single base or more.
# Expand each interval in genomic coordinates before applying that rule.
domain_labels <- function(control,ub,genes,readable) {
  n <- length(readable)
  peak <- lapply(c(control,list(ub=ub)),overlap_bins,n_bins=n)
  active <- peak$ac | peak$k4 | peak$atac
  all <- rbindlist(c(control,list(ub)))
  flank <- all[,.(start=pmax(0L,start-5000L),end=end+5000L)]
  cls <- rep(7L,n)
  cls[genes] <- 6L
  cls[overlap_bins(flank,n)] <- 5L
  cls[peak$ub] <- 4L
  cls[active] <- 3L
  cls[peak$me3] <- 1L
  cls[peak$me3 & active] <- 2L
  cls[!readable] <- 0L
  cls
}

# Treat each BED interval as [start,end), so end−1 is the last base of
# a peak. The earlier analysis used the boundary itself and cut distances
# on the other side of exact multiples of 5, 20, 100 and 500 kb.
nearest_ac <- function(ac,n) {
  peaks <- IRanges::reduce(IRanges::IRanges(ac$start+1L,ac$end))
  left <- IRanges::start(peaks)-1L
  right <- IRanges::end(peaks)
  midpoint <- (seq_len(n)-1L)*50L + 25L
  j <- findInterval(midpoint,left)
  after <- midpoint - right[pmax(1L,j)]
  before <- left[pmin(j+1L,length(left))]-midpoint
  after[j==0L] <- before[j==length(left)] <- NA_integer_
  after[is.na(after)] <- before[is.na(before)] <- .Machine$integer.max-1L
  gap <- pmin(pmax(0L,after+1L),before)
  earlier <- pmin(pmax(0L,after),before)
  list(db=findInterval(gap,c(0,5000,10000,20000,50000,100000,200000,500000),left.open=TRUE),
       dist=findInterval(earlier,c(1,5000,20000,100000,500000)))
}

# H3K27ac peaks are the alternative units of selection. A gain somewhere
# in the peak selects even the parts without a local gain. Record the
# number of overlapping calls as well as the final peak category.
label_ac_peaks <- function(ac,calls) {
  peaks <- IRanges::IRanges(ac$start+1L,ac$end)
  for (outcome in names(calls)) {
    db <- calls[[outcome]]
    hit <- IRanges::countOverlaps(peaks,IRanges::IRanges(db$start+1L,db$end))
    ac[, (outcome) := hit]
  }
  ac[, acpk:=fifelse(up>0,1L,fifelse(down+invariant==0L,2L,3L))]
  ac
}

# The same numerical boundary can put ties in opposite groups. For
# territory-weighted cuts use the first value whose cumulative fraction
# reaches the target. Score zero and missing scores remain separate.
cut_scores <- function(pc,weight,exclude_zero=TRUE,suffix="") {
  available <- is.finite(pc$ctrl) & weight>0L
  if (exclude_zero) available <- available & pc$ctrl!=0
  px <- pc$ctrl[available]
  w <- weight[available]
  ix <- order(px)
  fractions <- cumsum(w[ix])/sum(w)
  cuts <- vapply(c(.2,.4,.6,.8),function(p)px[ix[which(fractions>=p)[1L]]],numeric(1))
  result <- data.table(mode=suffix,boundary=cuts,tied_rows=vapply(cuts,function(z)sum(px==z),integer(1)))
  q <- q_low <- rep(NA_integer_,nrow(pc))
  q[available] <- findInterval(px,cuts)+1L
  q_low[available] <- findInterval(px,cuts,left.open=TRUE)+1L
  list(upper=q,lower=q_low,cuts=result)
}

# Type 7 interpolation can lose a bit when adjacent values differ by
# a single floating-point step. Use the historical interpolation from
# the closer endpoint, and keep the base R cut as a sensitivity.
cut_between <- function(values,prob) {
  x <- sort(values)
  index <- (length(x)-1)*prob
  left <- floor(index)+1L
  h <- index-floor(index)
  gap <- x[left+1L]-x[left]
  ifelse(h<.5,x[left]+h*gap,x[left+1L]-(1-h)*gap)
}
