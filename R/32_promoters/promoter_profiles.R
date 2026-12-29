# 32_promoters/promoter_profiles.R
# Observed/expected contacts for promoter-centered comparisons.
source("shared/measurements.R")
contact_samples <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
contact_offsets <- -200:200
pair_allowed <- abs(contact_offsets) >= 4L
max_lag <- 416L

# Autocorrelation of a zero-padded mask counts the valid pairs at every
# distance, including pairs whose count is zero. Round only this integer
# count and verify it independently at the checked distances below.
eligible_pairs <- function(valid) {
    n <- length(valid)
    x <- c(as.numeric(valid), numeric(2^ceiling(log2(2 * n)) - n))
    f <- fft(x)
    counts <- Re(fft(f * Conj(f), inverse = TRUE))[seq_len(max_lag + 1L)] / length(x)
    stopifnot(max(abs(counts - round(counts))) < 1e-7, min(counts) > 0)
    as.integer(round(counts))
}

# For lag j, sum B[i,j] * w[i+j] * w[i] over left-end bins i. The array
# kernel supplies the same ordered dot product as the source calculation.
# The expected value for a distance is this sum divided by eligible pairs.
contact_expectation <- function(band, w, valid, denominator) {
    n <- length(w)
    stopifnot(nrow(band) == n, ncol(band) == max_lag + 1L, all(w[!valid] == 0))
    np <- reticulate::import("numpy", convert = FALSE)
    right <- np$lib$stride_tricks$sliding_window_view(np$array(c(w, numeric(max_lag))), max_lag + 1L)
    numerator <- array_from_file(np$einsum("ij,ij,i->j", np$ascontiguousarray(band), right, np$array(w),
                                      dtype = "float64", optimize = FALSE))
    expected <- numerator / denominator
    for (lag in c(3L, 7L, 83L, 188L, 240L, 391L)) {
        i <- which(head(valid, -lag) & tail(valid, -lag))
        direct <- mean(w[i] * w[i + lag] * band[i, lag + 1L])
        stopifnot(length(i) == denominator[lag + 1L],
                  abs(expected[lag + 1L] - direct) <= 1e-10 * abs(direct))
    }
    stopifnot(all(is.finite(expected)), all(expected > 0))
    expected
}

# Both the central pixel and the 3 by 3 average require complete rows
# and columns. Indices are one-based here, offsets remain signed 5 kb units.
promoter_pairs <- function(tbin, valid) {
    n <- length(valid)
    complete <- valid & c(FALSE, head(valid, -1L)) & c(tail(valid, -1L), FALSE)
    center <- tbin + 1L
    mate <- outer(center, contact_offsets, "+")
    legal <- matrix(complete[pmax(1L, pmin(n, mate))], nrow = length(center))
    legal <- legal & complete[center]
    legal[, !pair_allowed] <- FALSE
    take <- which(legal, arr.ind = TRUE)
    list(valid = legal, i = center[take[, 1]], j = mate[take], rows = take)
}

# Divide each constituent pixel by its own distance expectation before
# averaging. The original accumulator used float32 at each of nine additions.
promoter_scores <- function(band, weights, curve, pairs) {
    a <- pairs$i
    b <- pairs$j
    three <- numeric(length(a))
    for (left in -1:1) for (right in -1:1) {
        i <- a + left
        j <- b + right
        lag <- abs(j - i)
        count <- band[cbind(pmin(i, j), lag + 1L)]
        observed <- count * weights[i] * weights[j]
        score <- observed / curve[lag + 1L]
        if (left == 0L && right == 0L) one <- float32(score)
        three <- float32(three + score / 9)
    }
    single <- smoothed <- matrix(NA_real_, nrow(pairs$valid), ncol(pairs$valid))
    single[pairs$rows] <- one
    smoothed[pairs$rows] <- three
    list(single = single, smoothed = smoothed)
}

# Directly inspect 15 pairs per chromosome with the original PCG64
# candidate ordering. The independent calculation sums in double precision.
probe_promoters <- function(band, weight, expected, sites, pairs, scores) {
    np <- reticulate::import("numpy", convert = FALSE)
    rng <- np$random$default_rng(85521L)
    selected <- which(t(pairs$valid), arr.ind = TRUE)[, c(2L, 1L), drop = FALSE]
    positions <- as.integer(array_from_file(rng$choice(as.integer(nrow(selected)),
                     size = as.integer(min(15L, nrow(selected))), replace = FALSE))) + 1L
    rbindlist(lapply(positions, function(pos) {
        u <- selected[pos, 1L]
        v <- selected[pos, 2L]
        anchor <- sites$tbin[u] + 1L
        partner <- anchor + contact_offsets[v]
        checks <- expand.grid(first = anchor + c(0, 1, -1), second = partner + c(0, 1, -1))
        distance <- abs(checks$second - checks$first)
        count <- band[cbind(pmin(checks$first, checks$second), distance + 1L)]
        value <- count * weight[checks$first] * weight[checks$second] / expected[distance + 1L]
        data.table(name = sites$name[u], offset = contact_offsets[v], direct = value[1],
                   single = scores$single[u, v], average = mean(value), smoothed = scores$smoothed[u, v])
    }))
}
# Each file contains a single chromosome and six matched libraries.
# Compress the original four-byte arrays without losing any precision.
save_promoter_profiles <- function(profile, file) {
    stopifnot(length(dim(profile)) == 3L)
    x <- list(size = dim(profile), names = dimnames(profile),
              values = writeBin(as.numeric(profile), raw(), size = 4L, endian = "little"))
    saveRDS(x, file)
}
read_promoter_profiles <- function(directory, age, method, width, chromosome) {
    path <- file.path(directory, "profiles", paste0(age, "_", method, "_", width, "_", chromosome, ".rds"))
    x <- readRDS(path)
    stopifnot(length(x$values) == 4 * prod(x$size))
    array(readBin(x$values, "numeric", n = prod(x$size), size = 4L, endian = "little"), x$size, dimnames = x$names)
}
