# 73_prefix_comparisons/matched_events.R
# Match the four *distributions*. Two events in the same stratum
# can correspond to different bases on different chromosomes.
source("73_prefix_comparisons/prefix_rates.R")

# Give a stratum the harmonic mean of the four counts. Distribute
# that mass evenly across observed events in the corresponding assay.
# Even the unmatched analysis shares one overall mass per channel.
event_weights <- function(x,method) {
  bin <- switch(method,none=rep(0L,nrow(x)),density=x$cpd,p7=x$p7_bin,wt=x$wt_bin)
  counts <- matrix(tabulate(bin*4L+x$ch,nbins=256L),ncol=4L,byrow=TRUE,
                   dimnames=list(NULL,prefix_labels))
  complete <- rowSums(counts>0)==4L
  mass <- numeric(nrow(counts))
  mass[complete] <- 4/rowSums(1/counts[complete, ,drop=FALSE])
  w <- mass[bin+1L]/counts[cbind(bin+1L,x$ch)]
  list(w=w,table=data.frame(stratum=0:63,counts,mass,complete))
}

# Sum in input order within each chromosome and channel. Fill empty
# combinations with zero even when the whole chromosome is absent.
event_sums <- function(x,weight) {
  block <- x$chr+19L*(x$ch-1L)
  value <- rowsum(weight,block)
  result <- matrix(0,19L,4L,dimnames=list(chromosomes,prefix_labels))
  result[as.integer(rownames(value))] <- value[,1]
  result
}
channel_sums <- function(x,weight) {
  sums <- rowsum(weight,x$ch)
  result <- setNames(numeric(4),prefix_labels)
  result[as.integer(rownames(sums))] <- sums[,1]
  result
}
