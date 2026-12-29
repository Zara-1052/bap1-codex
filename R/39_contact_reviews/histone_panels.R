# 39_contact_reviews/histone_panels.R
# Panel definitions used throughout the contact review. Preserve the
# original 25 kb file order when ranking tied mean percentiles.
source("shared/measurements.R")
source("shared/precision.R")
panel_names <- c("hub","ordinary","top01","next05_2","next2_10","top10","hub_ring","hub_local",
                 "hub_joint","hub_nohox","ac_top","ac_ordinary","early_hub")
cis_limits <- list(short = c(4, 40), middle = c(40, 120), long = c(120, Inf))
autosomes <- paste0("chr", 1:19)

# Each complete 25 kb window contains 500 native 50 bp signal values.
# Retain all complete autosomal bins in this table. Selection comes later.
track_means_25 <- function(track, bins, directory) {
    values <- numeric(nrow(bins))
    for (ch in autosomes) {
        i <- which(bins$chrom == ch & bins$end - bins$start == 25000L)
        stopifnot(identical(as.integer(bins$start[i]), as.integer((seq_along(i) - 1L) * 25000)))
        signal <- read_track(ch, track, directory)
        values[i] <- colMeans(matrix(signal[seq_len(length(i) * 500L)], nrow = 500L))
    }
    values
}

# Use average ranks within each library. Then break ties on the average
# rank by original bin order. These two choices are intentionally distinct.
control_ranks <- function(signals) {
    stopifnot(all(is.finite(signals)))
    ranks <- lapply(seq_len(ncol(signals)), function(i) {
        rank(-signals[, i], ties.method = "average") / nrow(signals)
    })
    combined <- Reduce(`+`, ranks) / length(ranks)
    percentile <- rank(combined, ties.method = "first") / length(combined) * 100
    list(library_ranks = do.call(cbind, ranks), combined = combined, percent = percentile)
}

# Find the largest set where every remaining hub has both a short and
# a long cis partner among the remaining hubs. A single pass can leave an
# orphan after a partner fails the other distance requirement.
joint_opportunities <- function(positions) {
    difference <- abs(outer(positions, positions, "-"))
    near <- difference >= 100000L & difference < 1000000L
    distant <- difference >= 3000000L
    local <- rowSums(near) > 0L
    keep <- local
    history <- list(local)
    while (any(keep)) {
        next_set <- keep & rowSums(near[, keep, drop = FALSE]) > 0L &
                           rowSums(distant[, keep, drop = FALSE]) > 0L
        if (identical(next_set, keep)) break
        keep <- next_set
        history[[length(history) + 1L]] <- keep
    }
    list(local = local, joint = keep, history = history)
}
