# 37_nuclear/timing_comparisons.R
# Aggregate before testing. Keep the high and low site means in each
# biological library so the genotype contrast can be recomputed directly.

group_libraries <- function(signal, dna, high, low, tracks, pools) {
    a <- colMeans(signal[high, , drop = FALSE])
    b <- colMeans(signal[low, , drop = FALSE])
    stopifnot(all(a > 0 & b > 0))
    ratio <- log2(a / b)
    typical <- colMeans(log2(signal[high, , drop = FALSE] + .25)) -
               colMeans(log2(signal[low, , drop = FALSE] + .25))
    labels <- as.data.table(tracks[c("mark", "track", "stage", "condition", "batch")])
    protein <- rbind(cbind(labels, method = "ratio", contrast = ratio, avg_high = a, avg_low = b),
                     cbind(labels, method = "average_log", contrast = typical, avg_high = a, avg_low = b))
    chemical <- rbindlist(lapply(names(dna), function(mark) {
        left <- colMeans(dna[[mark]][high, , drop = FALSE])
        right <- colMeans(dna[[mark]][low, , drop = FALSE])
        stopifnot(identical(names(left), pools$sample_id))
        data.table(mark, track = pools$sample_id, stage = pools$stage, condition = pools$condition,
                   batch = as.character(pools$batch), method = "mean", contrast = left - right,
                   avg_high = left, avg_low = right)
    }))
    rbind(protein, chemical)
}

# Fit multiple contrasts in one matrix, preserving identical per-library
# labels. Every column gets its own variance and allocation fraction.
library_tests <- function(libraries, tracks, pools, keys, by_batch = TRUE) {
    signature <- unique(libraries[, ..keys])
    signature[, comparison_id := .I]
    labeled <- signature[libraries, on = keys]
    assays <- list()
    for (name in unique(labeled$method)) {
        data <- labeled[method == name]
        if (name != "mean") {
            ids <- unique(data$comparison_id)
            stopifnot(identical(data$track, rep(tracks$track, length(ids))))
            m <- matrix(data$contrast, nrow = nrow(tracks), dimnames = list(tracks$track, NULL))
            fit <- as.data.table(track_effects(m, tracks))
            fit[, comparison_id := rep(ids, length.out = .N)]
            fit[, method := name]
            assays[[name]] <- fit
        } else {
            ids <- unique(data[, .(comparison_id, mark)])
            stopifnot(identical(data$track, rep(pools$sample_id, nrow(ids))))
            m <- matrix(data$contrast, nrow = nrow(pools), dimnames = list(pools$sample_id, NULL))
            fit <- as.data.table(pool_effects(m, pools))
            fit[, comparison_id := rep(ids$comparison_id, length.out = .N)]
            fit[, mark := rep(ids$mark, length.out = .N)]
            fit[, method := name]
            if (by_batch) {
                change <- m[13:16, , drop = FALSE] - m[9:12, , drop = FALSE]
                fit[age == "adult", c("B1", "B2") := .(colMeans(change[c(1, 3), , drop = FALSE]),
                                                        colMeans(change[c(2, 4), , drop = FALSE]))]
            }
            assays[[name]] <- fit
        }
    }
    result <- signature[rbindlist(assays, fill = TRUE), on = "comparison_id"]
    result[, comparison_id := NULL]
    result
}
