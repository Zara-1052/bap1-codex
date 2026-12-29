# 29_shipman/recovery_groups.R
# Reuse 29sh04 extreme membership. Require both groups to be supported
# after applying the extra condition. One row is one intergenic bin.
recovery_weights <- function(plan,keep,extra=NULL) {
  stopifnot(length(keep)==length(plan$row0),!any(plan$features$genic),!anyNA(keep))
  fields <- plan$features[,.(chrom,gc_bin,cpg_bin,other)]
  if (!is.null(extra)) fields[,external:=extra]
  stratum <- frankv(fields,cols=names(fields),ties.method="dense")
  hi <- plan$high & keep
  lo <- plan$low & keep
  h <- tabulate(stratum[hi],nbins=max(stratum))[stratum]
  l <- tabulate(stratum[lo],nbins=max(stratum))[stratum]
  mass <- (as.numeric(h)*l)/pmax(h+l,1L)
  high <- hi*mass/pmax(h,1L)
  low <- lo*mass/pmax(l,1L)
  if (min(sum(high),sum(low))<5) stop("Insufficient common support")
  high <- high/sum(high)
  low <- low/sum(low)
  stopifnot(max(abs(rowsum(high-low,stratum,reorder=FALSE)))<1e-7)
  list(high=high,low=low,group=stratum-1L)
}

# Each additional filter is defined without the held input library.
# Selection by the two other input files is crossed with an unrelated
# brain input estimate. No input count above 8 defines a new stratum.
recovery_criteria <- function(other_inputs,visibility,limits) {
  stopifnot(ncol(other_inputs)==2L)
  depth <- rowSums(other_inputs)
  present <- rep(TRUE,length(depth))
  covered <- visibility>=limits
  depth_class <- pmin(depth,8)
  brain <- quantile_bins(visibility,5L)$group
  list(original=list(keep=present),
       positive_input=list(keep=depth>0),
       positive_in_both=list(keep=rowSums(other_inputs>0)==2L),
       input_counts=list(keep=present,extra=depth_class),
       brain_input=list(keep=present,extra=brain),
       brain_middle=list(keep=covered),
       brain_and_input=list(keep=covered,extra=depth_class))
}
