# 32_promoters/chromosome_intervals.R
# Chromosome resampling shared by 32q, 33k and the regional context
# contrasts. Keep the actual observation as the first row of the matrix.
source("32_promoters/prediction_error.R")
interval_weights <- function() {
    rbind(observed = rep(1, 19L), chromosome_draws(1:19, n = 5000L, seed = 61784L))
}
# The numerator is summed before any division by the size of the group.
# If a resample has no eligible rows its mean is undefined for that arm.
resampled_mean <- function(y, take, chrom, weights) {
    accepted <- take & is.finite(y)
    counts <- tabulate(chrom[accepted], 19L)
    value <- numeric(19)
    totals <- rowsum(as.numeric(y[accepted]), chrom[accepted])
    value[as.integer(rownames(totals))] <- totals[, 1]
    denominator <- as.vector(weights %*% counts)
    as.vector(weights %*% value) / ifelse(denominator == 0, NA_real_, denominator)
}
interval <- function(series, prefix = "") {
    usable <- series[-1]
    usable <- usable[is.finite(usable)]
    limits <- quantile(usable, c(.025,.975))
    out <- data.table(mean = series[1L], low = limits[1], high = limits[2], n_boot = length(usable))
    setnames(out, paste0(prefix, names(out)))
    out
}
