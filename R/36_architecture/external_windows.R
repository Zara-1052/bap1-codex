# 36_architecture/external_windows.R
# Summarize one value per supported region in the primary pairs. Draw
# chromosomes with replacement, giving every included pair equal mass.
source("36_architecture/matching.R")
source("32_promoters/prediction_error.R")
external_contrasts <- function(regions, pairs, metrics) {
    stopifnot(!anyDuplicated(regions$idx))
    gain <- match(pairs$gain_idx, regions$idx)
    loss <- match(pairs$loss_idx, regions$idx)
    rbindlist(lapply(metrics, function(name) {
        x <- regions[[name]][gain]
        y <- regions[[name]][loss]
        use <- is.finite(x + y)
        delta <- x[use] - y[use]
        draw <- pair_resampling(matrix(delta, ncol = 1), pairs$chrom[use], 716L, 4000L)
        bounds <- quantile(draw, c(.025,.975), names = FALSE)
        data.table(metric = name, pairs = length(delta), gain = mean(x[use]), loss = mean(y[use]),
            difference = mean(delta), chr_lo = bounds[1L], chr_hi = bounds[2L],
            positive = sum(delta > 0), negative = sum(delta < 0))
    }))
}
