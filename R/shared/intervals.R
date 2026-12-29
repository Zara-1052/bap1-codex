# shared/intervals.R
# Coordinates are zero-based and half-open. All inputs here refer to one
# chromosome except as_bed_ranges() and overlaps_bed(), which also take chrom.
as_bed_ranges <- function(x) {
  GenomicRanges::GRanges(x$chrom, IRanges::IRanges(x$start + 1L, x$end))
}
overlaps_bed <- function(query, subject) {
  GenomicRanges::countOverlaps(as_bed_ranges(query), as_bed_ranges(subject),
                               ignore.strand = TRUE) > 0L
}

# At a boundary x, include all preceding bins and only the covered bases of
# the current bin. Subtraction cancels any part of the first bin before start.
signal_mean <- function(signal, start, end, step = 50L) {
  stopifnot(all(start >= 0 & end > start & end <= step * length(signal)))
  cumulative <- c(0, cumsum(as.numeric(signal)))
  integral <- function(x) {
    whole <- x %/% step
    partial <- x %% step
    step * cumulative[whole + 1L] + partial * signal[pmin(whole + 1L, length(signal))]
  }
  (integral(end) - integral(start)) / (end - start)
}

# Positions must be sorted. The two indices count sites strictly before the
# left and right edges. A site exactly at the right edge belongs to the next bin.
site_bounds <- function(pos, start, end) {
  left <- findInterval(start, pos, left.open = TRUE)
  right <- findInterval(end, pos, left.open = TRUE)
  list(left = left, right = right, n = right - left)
}
site_sum <- function(x, bounds) {
  cumulative <- c(0, cumsum(as.numeric(x)))
  cumulative[bounds$right + 1L] - cumulative[bounds$left + 1L]
}
site_mean <- function(x, bounds) {
  denominator <- bounds$n
  denominator[denominator == 0L] <- NA_integer_
  site_sum(x, bounds) / denominator
}
