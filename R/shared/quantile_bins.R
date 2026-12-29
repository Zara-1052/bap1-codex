# shared/quantile_bins.R
# Right-closed quantile intervals as in pandas 2.3 qcut. Return one-based
# bin IDs. Keep equal observed values together, even across a tied boundary.
# Percent conversion and interpolation from the nearer end preserve which
# side a cutpoint falls on when a sample quantile coincides with an observation.
quantile_bins <- function(x, n, drop_duplicates = TRUE) {
  stopifnot(n >= 1, n == as.integer(n))
  sorted <- sort(x[!is.na(x)])
  if (!length(sorted)) stop("No observations for quantiles")
  p <- (seq.int(0,n) * (1 / n) * 100) / 100
  p[n + 1] <- 1
  position <- (length(sorted) - 1) * p
  lower <- floor(position)
  fraction <- position - lower
  a <- sorted[lower + 1L]
  b <- sorted[pmin(lower + 2L, length(sorted))]
  boundaries <- ifelse(fraction < .5, a + (b - a) * fraction, b - (b - a) * (1 - fraction))
  if (!drop_duplicates && anyDuplicated(boundaries) && n > 1) stop("Tied quantile boundaries")
  if (n == 1) return(ifelse(is.na(x), NA_integer_, 1L))
  boundaries <- unique(boundaries)
  if (length(boundaries) < 2L) return(rep(NA_integer_, length(x)))
  cut(x, boundaries, right = TRUE, include.lowest = TRUE, labels = FALSE)
}
