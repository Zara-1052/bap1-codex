# 65_methylation_panels/autosome_resampling.R
# The review reset its NumPy generator at every comparison. Draw
# 19 chromosome labels with replacement in the original lexical order.
# R aggregates the gene and peak data and performs all statistics.
chromosome_samples <- function(chrom,seed=20261219L,n=2000L) {
  labels <- sort(unique(chrom),method="radix")
  stopifnot(setequal(labels,mouse_autosomes))
  n_chr <- length(labels)
  generator <- reticulate::import("numpy",convert=FALSE)$random$default_rng(seed)
  index <- array_from_file(generator$integers(0L,n_chr,size=reticulate::tuple(n,n_chr)))+1L
  multiplicity <- t(apply(index,1,tabulate,nbins=n_chr))
  colnames(multiplicity) <- labels
  list(index=index,labels=labels,times=multiplicity)
}
# A sampled chromosome contributes all its observations each time it
# appears. An unweighted mean of chromosome means would change the unit.
resampled_means <- function(x,chrom,draws) {
  sums <- rowsum(cbind(x,n=1),factor(chrom,levels=draws$labels),reorder=TRUE)
  stopifnot(identical(rownames(sums),draws$labels))
  agg <- draws$times %*% sums
  agg[,1:ncol(x),drop=FALSE]/agg[,"n"]
}
percentiles <- function(x) quantile(x[is.finite(x)],c(.025,.975),type=7,names=FALSE)
# Like pandas qcut, discard repeated breakpoints and put any boundary
# value in the bin on the left. When an equal-sized decile is required
# use rank(...,ties.method="first") before calculating the breakpoints.
quantile_group <- function(x,n=10L,equal_count=FALSE) {
  value <- if (equal_count) rank(x,ties.method="first",na.last="keep") else x
  boundary <- unique(quantile(value,0:n/n,type=7,na.rm=TRUE,names=FALSE))
  stopifnot(length(boundary)>1L)
  list(id=cut(value,breaks=boundary,right=TRUE,include.lowest=TRUE,labels=FALSE),boundary=boundary)
}
