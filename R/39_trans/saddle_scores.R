# 39_trans/saddle_scores.R
# For a given rank table, keep numerator and denominator apart until
# every chromosome is included. Empty sparse cells still enter counts.
corner_estimate <- function(sum_hh,count_hh,sum_mixed,count_mixed) {
    high <- sum_hh/count_hh
    cross <- sum_mixed/count_mixed
    data.table(sum_hh,count_hh,sum_mixed,count_mixed,high,cross,score=high/cross)
}
matrix_score <- function(observed,possible,width) {
    sets <- select_classes(observed,width)
    high <- sets$top
    low <- sets$bottom
    corner_estimate(sum(observed[high,high]),sum(possible[high,high]),
                    sum(observed[high,low]),sum(possible[high,low]))
}

# Compare the 20 Mb segment calculation with the full rank grid. Every
# opposite orientation has the same block product under resampling.
block_arrays <- function(sums,opportunities,width,regime) {
    included <- if (width==4L) 1L else c(1L,3L)
    channels <- sums[,,,regime]
    components <- opportunities[[as.character(width)]][[regime]]
    hh <- collapse_status(channels,included)
    mixed <- collapse_status(channels,included+1L)
    list(high=hh+t(hh),mixed=mixed+t(mixed),n_high=components$hh,n_mixed=components$hl)
}
weight_scores <- function(components,weights) {
    # Each input row is one vector of genomic segment multiplicities.
    # A block occurs v[i]*v[j] times in the resampled contact map.
    totals <- lapply(components,function(x) rowSums((weights%*%x)*weights))
    high <- totals$high/totals$n_high
    mixed <- totals$mixed/totals$n_mixed
    high/mixed
}
