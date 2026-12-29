# 39_contact_reviews/short_contacts.R
# Rebuild all complete short-range 25 kb pixels from the separate 5 kb
# parent diagonals. The eligibility rule acts at 25 kb in this analysis.
source("39_contact_reviews/pair_expectation.R")
short_pixels <- function(raw, valid) {
    n <- length(valid)
    gaps <- 4:39
    possible <- vapply(gaps, function(gap) {
        valid & c(valid[(gap + 1L):n], rep(FALSE,gap))
    }, logical(n))
    # Enumerate offsets within source bins so each fitted margin receives
    # terms in ascending partner order. Each 5 kb matrix begins at lag zero.
    pair <- which(t(possible), arr.ind = TRUE)
    left <- pair[,2L]
    gap <- gaps[pair[,1L]]
    right <- left + gap
    first <- (left-1L)*5L + 1L
    stopifnot(max(first)+4L <= nrow(raw), max(gap)*5L + 5L <= ncol(raw))
    count <- numeric(length(left))
    for (i in 0:4) for (j in 0:4) {
        count <- count + raw[cbind(first+i, 5L*gap + j - i + 1L)]
    }
    list(possible = possible, left = left, right = right, gap = gap, count = count)
}

short_expectation <- function(pixel, weight) {
    n <- length(weight)
    i <- pixel$left
    j <- pixel$right
    value <- pixel$count * weight[i] * weight[j]
    possible <- colSums(pixel$possible)
    stopifnot(min(possible) > 0)
    observed <- matrix(0, n, 36L)
    observed[cbind(i,pixel$gap-3L)] <- value
    offset <- numeric(n)
    offset[5:40] <- colSums(observed)
    margins <- rowSums(observed) + contact_totals(value,j,n)
    model <- conditional_fit(offset, margins)
    uniform <- numeric(n)
    uniform[5:40] <- offset[5:40] / possible
    list(observed = observed, uniform = uniform, model = model)
}

# For either a fixed class or a set of loop coordinates, measure the
# same three totals at the exact supplied pixel addresses.
pixel_sums <- function(fit, left, right) {
    gap <- right - left
    observed <- sum(fit$observed[cbind(left,gap-3L)])
    uniform <- sum(fit$uniform[gap+1L])
    expected <- fit$model$weight[left] * fit$model$weight[right] * fit$model$theta[gap+1L]
    data.table(n_pairs = length(left), observed, uniform, conditional = sum(expected))
}
