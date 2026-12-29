# 45_acquisition/annotation_intervals.R
# Distance counts the number of bases between two positions, including
# zero at an annotated base. Coverage counts overlapping bases once.
annotation_distance <- function(start,end,sites) {
  if (!nrow(sites))
    return(list(distance=rep(-1L,length(start)),covered=integer(length(start))))
  # Merge overlapping and adjacent reference intervals before coverage.
  intervals <- IRanges::reduce(IRanges::IRanges(sites$start+1L,sites$end))
  left <- BiocGenerics::start(intervals) - 1L
  right <- BiocGenerics::end(intervals)
  lengths <- c(0,cumsum(as.numeric(right-left)))
  preceding <- function(x) {
    n <- findInterval(x,right)
    partial <- pmax(0,x-left[pmin(length(left),n+1L)])
    partial[n==length(left)] <- 0
    lengths[n+1L] + partial
  }
  coverage <- preceding(end)-preceding(start)
  center <- start + 250L
  before <- findInterval(center,right)
  next_distance <- pmax(0,left[pmin(length(left),before+1L)]-center)
  next_distance[before==length(left)] <- Inf
  previous_distance <- center-right[pmax(1L,before)]+1L
  previous_distance[before==0L] <- Inf
  distance <- pmin(previous_distance,next_distance)
  stopifnot(all(distance>=0), all(coverage>=0 & coverage<=end-start))
  list(distance=as.integer(distance),covered=as.integer(coverage))
}
