# 36_architecture/partner_fit.R
# Condition on every endpoint's total and every genomic stratum's total.
# The observed and expected vectors include all eligible zero-count pairs.
source("shared/measurements.R")
source("36_architecture/contact_range.R")
external_maps <- c("B0","B7","B14","B21","B28","B56","B175","old","B637","B14L","B14H",
          "B56L","B56H","F14","F56","D","Astm","Oligm","MLIm","PC2m","Asty","MLIy","PC1y")

# Each pair is stored once, ordered by its first endpoint and then second.
# The distance is measured between actual megabase centers. Gaps persist.
contact_edges <- function(d, channel) {
    n <- nrow(d)
    i <- rep(seq_len(n - 1L), (n - 1L):1L)
    j <- sequence((n - 1L):1L, from = 2:n)
    chrom <- as.integer(sub("chr", "", d$chrom))
    separation <- (d$center[j] - d$center[i]) %/% 1000000L
    cis <- chrom[i] == chrom[j]
    selected <- switch(channel, trans = !cis, near = cis & separation >= 2L & separation < 10L,
                       ultra = cis & separation >= 10L)
    i <- i[selected]
    j <- j[selected]
    offset <- if (channel == "trans") chrom[j] - 1L else separation[selected]
    stratum <- (chrom[i] - 1L) * 200L + offset
    count <- tabulate(stratum + 1L)
    enough <- count[stratum + 1L] >= 12L
    block <- stratum[enough]
    i <- i[enough]
    j <- j[enough]
    stopifnot(all(d$idx[i] < d$idx[j]))
    list(i = i, j = j, group = match(block, sort(unique(block))),
         packed = contact_cell(d$idx[i], d$idx[j]), chromosomes = chrom,
         group_codes = sort(unique(block)), omitted = sum(!enough), possible = length(enough))
}

# Allocate a zero for endpoints that do not occur in this distance
# class. Sum in source edge order, first by each side, then add sides.
edge_totals <- function(value, group, n) {
    grouped <- rowsum(value, group, reorder = FALSE)
    total <- numeric(n)
    total[as.integer(rownames(grouped))] <- grouped[,1L]
    total
}
fit_contacts <- function(i, j, strata, observed, n, tolerance = 1e-5, maximum = 400L) {
    observed <- as.numeric(observed)
    classes <- max(strata)
    by_stratum <- function(v) edge_totals(v, strata, classes)
    at_ends <- function(v) edge_totals(v, i, n) + edge_totals(v, j, n)
    target <- at_ends(observed)
    active <- target > 0
    stopifnot(all(active == (tabulate(i,n) + tabulate(j,n) > 0L)))
    totals <- by_stratum(observed)
    stopifnot(all(totals > 0))
    expected <- (totals / tabulate(strata, classes))[strata]
    for (step in 0:(maximum - 1L)) {
        current <- at_ends(expected)
        scale <- rep(1, n)
        scale[active] <- target[active] / current[active]
        error <- max(abs(scale - 1))
        if (error < tolerance) break
        # Each edge acts on two margins. Split the multiplicative change
        # between endpoints, then restore each stratum's total exactly.
        multiplier <- sqrt(scale)
        expected <- expected * (multiplier[i] * multiplier[j])
        expected <- expected * (totals / by_stratum(expected))[strata]
    }
    if (error >= tolerance) stop("Contact fit did not converge, relative margin error ", error)
    stopifnot(max(abs(by_stratum(expected) / totals - 1)) < tolerance)
    checks <- data.table(n = length(i), iter = step, error = error, min_E = min(expected),
             median_E = median(expected), max_E = max(expected), zero = mean(observed == 0), total = sum(observed))
    list(expected = expected, score = observed / expected - 1, diagnostic = checks)
}

# A sufficient statistic for linear projections. The last column retains
# an intercept. The pair key uses chromosome numbers minus one so that
# integer division and remainder recover its two incident chromosomes.
chromosome_products <- function(values, labels, first, second) {
    keys <- (first - 1L) * 19L + second - 1L
    blocks <- split(seq_len(nrow(values)), keys)
    ids <- as.integer(names(blocks))
    stopifnot(!is.unsorted(ids), ncol(values) == length(labels))
    dimension <- length(labels) + 1L
    gram <- array(0, c(length(ids), dimension, dimension))
    for (i in seq_along(blocks)) {
        x <- cbind(values[blocks[[i]], , drop = FALSE], 1)
        gram[i, , ] <- crossprod(x)
    }
    list(gram = gram, keys = ids, labels = labels)
}
