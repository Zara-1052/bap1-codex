# 80_discordance/chromatin_profiles.R
# The midpoints and the 50 bp tracks answer different questions.
# Keep their measurement functions separate through the window step.
source("80_discordance/intervals.R")
source("shared/measurements.R")

# Require the stored mapping quality before removing repeated
# endpoints. Use the right center for even spans throughout this
# study. Reusing the chapter 46 grid would place these one base left.
unique_midpoints <- function(x) {
  keep <- x$mapq>=30L
  left <- as.integer(x$left[keep])
  span <- as.integer(x$span[keep])
  stopifnot(length(left)>0L,all(span>0L),all(left>=0L))
  if (is.unsorted(left) || any(diff(span)[diff(left)==0L]<0L)) {
    j <- order(left,span,method="radix")
    left <- left[j]
    span <- span[j]
  }
  first <- c(TRUE,diff(left)!=0L | diff(span)!=0L)
  sort.int(left[first]+span[first]%/%2L,method="radix")
}
count_bands <- function(midpoint,boundaries) {
  # Count bases strictly before each endpoint. A fragment exactly
  # at a right boundary contributes to the next interval.
  index <- matrix(findInterval(as.vector(boundaries),midpoint,left.open=TRUE),ncol=4L)
  index[,2]-index[,1]+index[,4]-index[,3]
}
track_bands <- function(signal,boundaries) {
  # Integrate whole 50 bp bins and the actual number of bases
  # of the next bin. A two-arm mean weights bases, not the arms.
  cumulative <- c(0,as.numeric(stats::filter(signal,1,method="recursive"))*50)
  bin <- boundaries %/% 50L
  prefix <- cumulative[bin+1L]+(boundaries%%50L)*signal[bin+1L]
  amount <- prefix[,2]+prefix[,4]-prefix[,1]-prefix[,3]
  stopifnot(all(is.finite(amount)),min(amount)> -1e-4)
  width <- boundaries[,2]-boundaries[,1]+boundaries[,4]-boundaries[,3]
  float32(pmax(amount,0)/width)
}
load_band_counts <- function(name,folder="80_discordance/marks") {
  readRDS(file.path(folder,paste0(name,".rds")))
}
