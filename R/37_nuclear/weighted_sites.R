# 37_nuclear/weighted_sites.R
# Site weighting for the normal activity comparisons. Retain a separate
# weight for each tail. No site contributes to both tails of one contrast.

# Each nonempty tail gets unit mass. An overlap stratum gets total weight
# proportional to n_high * n_low / (n_high + n_low) on both sides.
two_tail_weights <- function(high, low) {
    stopifnot(!any(high & low), sum(high) > 10L, sum(low) > 10L)
    list(high = high / sum(high), low = low / sum(low))
}
stratified_overlap <- function(values, positive, include, n_bins) {
    i <- which(include)
    classes <- values[i]
    if (is.numeric(classes)) classes <- quantile_bins(classes, n_bins)
    stopifnot(!anyNA(classes), all(c(TRUE, FALSE) %in% positive[i]))
    proportion <- ave(as.numeric(positive[i]), classes, FUN = mean)
    high <- low <- numeric(length(include))
    high[i] <- positive[i] * (1 - proportion)
    low[i] <- (!positive[i]) * proportion
    stopifnot(sum(high) > 0, abs(sum(high) - sum(low)) < 1e-9, all(is.finite(high + low)))
    list(high = high / sum(high), low = low / sum(low))
}
# Signals are ranked across the entire distal, DNA-supported panel.
# Restrict the weights to a subset only after assigning these percentiles.
site_percentiles <- function(signal) {
    apply(signal, 2L, function(x) rank(x, ties.method = "average") * 100 / length(x))
}
weighted_columns <- function(weight, matrix) {
    use <- which(weight > 0)
    z <- matrix[use, , drop = FALSE]
    setNames(as.vector(crossprod(weight[use], z)), colnames(z))
}
# One vector per library, in raw, logged and ranked units. DNA remains
# in percentage points, keeping each matched center and flank together.
weighted_values <- function(w, panel, ranks) {
    signal <- weighted_columns(w, panel$signal)
    stopifnot(all(signal > 0), abs(sum(w) - 1) < 1e-9)
    i <- which(w > 0)
    average_log <- weighted_columns(w[i], log2(panel$signal[i, , drop = FALSE] + .25))
    list(signal = signal, ratio = log2(signal), log = average_log, rank = weighted_columns(w, ranks),
         dna = lapply(panel$dna, function(z) weighted_columns(w, z)))
}
# Contrast one or two pairs of site sets at a time. If a third and
# fourth term are present the signed expression is A - B + C - D.
weighted_contrast <- function(values, terms, tracks, pools) {
    signs <- rep(c(1, -1), length.out = length(terms))
    difference <- function(field, endpoint = NULL) {
        inputs <- lapply(terms, function(k) {
            x <- values[[k]][[field]]
            if (is.null(endpoint)) x else x[[endpoint]]
        })
        Reduce("+", Map("*", inputs, signs))
    }
    libraries <- list()
    for (method in c("ratio", "log", "rank")) {
        y <- difference(method)
        stopifnot(identical(names(y), tracks$track))
        libraries[[method]] <- data.table(tracks[c("track", "mark", "stage", "batch", "condition")],
                                          method = method, contrast = y)
    }
    for (name in names(values[[terms[1L]]]$dna)) {
        y <- difference("dna", name)
        stopifnot(identical(names(y), pools$sample_id))
        libraries[[name]] <- data.table(track = pools$sample_id, mark = name, stage = pools$stage,
                    batch = as.character(pools$batch), condition = pools$condition, method = "mean", contrast = y)
    }
    rbindlist(libraries)
}
