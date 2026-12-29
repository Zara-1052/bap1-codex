# 73_prefix_comparisons/prefix_rates.R
# Rate changes in the four early R1 prefixes. OxBS estimates M,
# BS estimates S, and signed H is S minus M on the indicated support.
source("73_prefix_comparisons/read_windows.R")
prefix_effect <- function(means) {
  m <- means[,"tkOx"]-means[,"wtOx"]
  s <- means[,"tkBs"]-means[,"wtBs"]
  cbind(m=m,s=s,h=s-m)
}
# First row is the observed comparison. The remaining rows repeat
# all positions on a chromosome together. This is genomic variation.
prefix_limits <- function(values,quantity="term") {
  bounds <- chromosome_limits(values[-1, ,drop=FALSE])
  intervals <- data.frame(term=colnames(values),mean=values[1, ],
                          lo=bounds[,1],hi=bounds[,2],row.names=NULL)
  names(intervals)[1] <- quantity
  intervals
}
prefix_matrices <- function(rows,column) {
  empty <- matrix(0,nrow=19L,ncol=4L,dimnames=list(chromosomes,prefix_labels))
  key <- cbind(match(rows$chrom,chromosomes),match(rows$assay,prefix_labels))
  stopifnot(!anyNA(key),!anyDuplicated(key,MARGIN=1L))
  empty[key] <- rows[[column]]
  empty
}
