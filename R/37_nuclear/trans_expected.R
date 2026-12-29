# 37_nuclear/trans_expected.R
# For a fixed bin, separate total trans availability from preference.
# Preserve the observed totals to each partner chromosome.

# In the primary calculation product is ordinary R matrix multiplication.
# Its optional argument changes only the numerical order in a replay.
expected_contacts <- function(x, basis, product = base::`%*%`) {
    g <- ncol(basis$q)
    size <- basis$size
    n <- size[, "all"]
    total <- x$block[, , g, g]
    stopifnot(all(total[row(total) != col(total)] > 0), all(diag(total) == 0))
    near <- function(a, b) all(abs(a - b) <= 1e-7 + 1e-8 * abs(b))
    sum_by_chromosome <- function(y) as.matrix(Matrix::crossprod(basis$incidence, y))
    stopifnot(near(rowSums(x$marginals), x$observed[, g]),
              near(crossprod(basis$q, x$observed), apply(x$block, 3:4, sum)),
              near(sum_by_chromosome(x$marginals), total))

    # Expected if all valid bin pairs in each chromosome pair are equal.
    equal_pair_mean <- total / outer(n, n)
    expected <- as.matrix(basis$incidence %*% product(equal_pair_mean, size))
    # Average of the per-block observed/expected values. A panel cannot
    # supply trans partners on the source chromosome itself.
    available <- sweep(-size, 2L, colSums(size), "+")
    denominator <- as.matrix(basis$incidence %*% available)
    oe <- x$oe
    positive <- denominator > 0
    oe[positive] <- oe[positive] / denominator[positive]
    oe[!positive] <- 0

    # For source chromosome a, estimate what fraction of a-b contacts
    # terminates in each panel on b. Multiply those fractions by the
    # observed number from each source bin to that partner chromosome.
    conditional <- matrix(0, nrow(basis$q), g)
    for (a in seq_along(n)) {
        fractions <- x$block[a, , g, ]
        other <- total[a, ] > 0
        fractions[other, ] <- fractions[other, ] / total[a, other]
        rows <- basis$ids[[a]]
        conditional[rows, ] <- product(x$marginals[rows, ], fractions)
    }
    stopifnot(all(is.finite(conditional)), near(conditional[, g], x$observed[, g]),
              near(sum_by_chromosome(conditional), sum_by_chromosome(x$observed)),
              abs(mean(oe[basis$good, g]) - 1) < 1e-7)
    list(observed = x$observed, expected = expected, conditional = conditional, oe = oe)
}
# One saved table per library with separate raw and balanced columns.
# A companion array preserves every chromosome-by-panel pair.
contact_tables <- function(measured, grid, basis, product = base::`%*%`) {
    keep <- basis$good
    groups <- colnames(basis$q)
    bins <- cbind(grid$bins[keep], as.data.table(grid$fraction[keep, ]))
    blocks <- list(size = basis$size, chrom = rownames(basis$size), names = groups)
    details <- measured$depth
    for (label in names(measured$count)) {
        x <- measured$count[[label]]
        values <- expected_contacts(x, basis, product)
        blocks[[label]] <- x$block
        details[[paste0("valid_trans_", label)]] <- sum(x$block[, , length(groups), length(groups)]) / 2
        for (metric in names(values)) {
            fields <- paste(label, metric, groups, sep = "_")
            bins[, (fields) := as.data.table(values[[metric]][keep, ])]
        }
        cis_fields <- paste(label, "cis", c("near", "mid", "far", "long"), sep = "_")
        bins[, (cis_fields) := as.data.table(x$cis[keep, ])]
    }
    stopifnot(all(vapply(bins[, -(1:3)], function(v) all(is.finite(v)), TRUE)))
    list(bins = bins, blocks = blocks, details = details)
}
