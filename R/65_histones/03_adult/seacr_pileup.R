# 65_histones/03_adult/seacr_pileup.R
# From one chromosome's paired fragments to two independent estimates
# of SEACR height. The input coordinates are zero-based and half-open.
# Called by 65o from research/R.

# Lab processing kept all duplicates or at most one fragment per
# distinct pair of outer ends. Keep MAPQ independent of deduplication.
# This step precedes the local interval restriction.
fragment_classes <- function(left,span,mapq) {
  stopifnot(all(span>0L),all(span<65536),all(left>=0L),all(left<2^28))
  unique_endpoints <- !duplicated(left*65536+span)
  short <- span<120L
  list(all_dup=rep(TRUE,length(left)),all_dedup=unique_endpoints,
       lt120_dup=short,lt120_dedup=short & unique_endpoints,
       all_dup_q30=mapq>=30L)
}

# Sum +1 at the left edge and -1 at the right edge as run-length
# encoded coverage. Restrict to fragments touching a requested region
# or edge to avoid allocating an entire base-by-base chromosome vector.
# IRanges uses one-based positions. The width stays end minus start.
coverage_at_peaks <- function(left,span,keep,chrom_length) {
  fragments <- IRanges(start=left[keep]+1L,width=span[keep])
  coverage(fragments,width=chrom_length+1L,method="sort")
}
interval_summary <- function(cov,peaks) {
  peak <- Views(cov,start=peaks$start+1L,end=peaks$end)
  highest <- Views(cov,start=peaks$rs+1L,end=peaks$re)
  # Base before start is position start in one-based notation.
  # The first base beyond the peak is end+1.
  outside <- peaks$start==0L | as.integer(cov[pmax(1L,peaks$start)])==0L
  right <- as.integer(cov[peaks$end+1L])==0L
  data.frame(mx=viewMaxs(highest),sm=viewSums(peak),
             edge=outside & right,contig=viewMins(peak)>0L,whole_max=viewMaxs(peak))
}

# A second way to find the maximum of [s,e) computes pileup at s
# and at each start in the interval. Coverage cannot rise anywhere
# else. Tied ends and starts both count in the subtraction at x.
point_max <- function(left,right,s,e) {
  left <- sort(left,method="radix")
  right <- sort(right,method="radix")
  before <- findInterval(s,left,left.open=TRUE)
  n <- findInterval(e,left,left.open=TRUE)-before
  index <- rep.int(before,n)+sequence(n)
  group <- sequence(n+1L)
  position <- integer(length(group))
  position[group==1L] <- s
  position[group>1L] <- left[index]
  value <- findInterval(position,left)-findInterval(position,right)
  as.integer(viewMaxs(Views(Rle(value),start=which(group==1L),width=n+1L)))
}

# Intersect half-open fragment spans with the union of all test
# neighborhoods. Extending by one base on either side preserves
# the edge test. Include SEACR's max region even for a split row.
informative <- function(left,right,peaks) {
  regions <- IRanges(start=pmin(peaks$start,peaks$rs),end=pmax(peaks$end,peaks$re)+1L)
  union <- reduce(regions)
  starts <- start(union)-1L
  ends <- end(union)
  findInterval(right,starts,left.open=TRUE)>findInterval(left,ends)
}
