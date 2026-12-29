# 39_contact_reviews/pair_expectation.R
# A valid pair with no reads still contributes to the denominator.
# The first row or vector element is offset zero. The cis model excludes it.
#
# Sum products along each offset. Appending zeros prevents a circular
# correlation from creating an artificial pair across chromosome ends.
diagonal_products <- function(x) {
    if (is.null(dim(x))) {
        n <- length(x)
        size <- nextn(2L * n)
        f <- fft(c(x, numeric(size - n)))
        return(Re(fft(f * Conj(f), inverse = TRUE))[seq_len(n)] / size)
    }
    n <- nrow(x)
    size <- nextn(2L * n)
    y <- rbind(x, matrix(0, size - n, ncol(x)))
    f <- mvfft(y)
    Re(mvfft(f * Conj(f), inverse = TRUE))[seq_len(n), , drop = FALSE] / size
}

# Exact counts on the full-length grid. The FFT is a fast way to sum
# the pair indicators; rounding is justified by the explicit tolerance.
pair_counts_by_offset <- function(targets) {
    potential <- diagonal_products(targets * 1)
    stopifnot(max(abs(potential - round(potential))) < 1e-7)
    round(potential)
}
expected_margins <- function(theta, weight) {
    n <- length(weight)
    size <- nextn(2L * n)
    stopifnot(length(theta) == n, theta[1L] == 0)
    symmetric <- c(theta, numeric(size - 2L*n + 1L), rev(theta[-1L]))
    padded <- c(weight, numeric(size - n))
    by_offset <- Re(fft(fft(symmetric) * fft(padded), inverse = TRUE))[seq_len(n)] / size
    weight * by_offset
}

# Fit theta[d] × w[i] × w[j] on the complete set of candidate pairs.
# Observed raw counts and ICE-weighted counts can both be used. Each step
# restores the separation totals, then splits the required adjustment
# between both contact endpoints. Bins with no contacts get weight zero.
conditional_fit <- function(diagonal, row, tolerance = 2e-6, maximum = 5000L) {
    stopifnot(length(row) == length(diagonal), min(row) >= 0, min(diagonal) >= 0,
          diagonal[1L] == 0, abs(sum(row) - 2 * sum(diagonal)) <= 1e-8 + 1e-10 * sum(row))
    used <- row > 0
    present <- diagonal > 0
    if (!any(used)) return(list(weight = row, theta = diagonal,
                             diagnostic = data.table(iters = 0L, worst = 0, total_error = 0)))
    weight <- as.numeric(used)
    theta <- numeric(length(row))
    for (step in seq_len(maximum)) {
        possible <- diagonal_products(weight)
        stopifnot(all(possible[present] > 0))
        theta[present] <- diagonal[present] / possible[present]
        predicted <- expected_margins(theta, weight)
        invalid <- which(used & predicted <= 0)
        if (length(invalid)) stop("Non-positive expectation at endpoint ", invalid[1L])
        ratio <- row[used] / predicted[used]
        worst <- max(abs(1 - 1 / ratio))
        total_error <- sum(abs(row - predicted)) / sum(row)
        if (worst <= tolerance && total_error <= 1e-7) {
            stopifnot(all(abs(possible * theta - diagonal) <= 1e-8 + 1e-10 * diagonal))
            return(list(weight = weight, theta = theta,
                        diagnostic = data.table(iters = step, worst, total_error)))
        }
        weight[used] <- weight[used] * sqrt(ratio)
        weight[used] <- weight[used] / mean(weight[used])
    }
    stop("Margin mismatch after ", maximum, " updates, max ", sprintf("%.17g", worst),
         ", L1 ", sprintf("%.17g", total_error))
}

# Identical rows of panel membership can be collapsed before summation.
# Sort the binary vectors like the original release, FALSE before TRUE.
panel_codes <- function(targets) {
    number <- as.vector((targets * 1) %*% 2^rev(0:(ncol(targets)-1L)))
    keys <- sort(unique(number))
    labels <- targets[match(keys, number), , drop = FALSE] * 1
    list(labels = labels, code = match(number, keys))
}
trans_reference <- function(block, labels, left, right) {
    total <- sum(block)
    stopifnot(total > 0, is.finite(total))
    actual <- colSums((block %*% labels) * labels)
    # Products of the endpoint totals are additive within a panel.
    row <- drop(crossprod(rowSums(block), labels))
    col <- drop(crossprod(colSums(block), labels))
    conditional <- row * col / total
    pairs <- drop(crossprod(left, labels)) * drop(crossprod(right, labels))
    uniform <- total * pairs / (sum(left) * sum(right))
    list(observed = actual, uniform = uniform, conditional = conditional, n_pairs = pairs)
}

# Preserve source order for repeated indices. Empty combinations have
# zero observed counts even if there are no possible pairs in this panel.
contact_totals <- function(values, group, n) {
    total <- numeric(n)
    if (length(values)) {
        sums <- rowsum(values, group, reorder = FALSE)
        total[as.integer(rownames(sums))] <- sums[, 1L]
    }
    total
}
