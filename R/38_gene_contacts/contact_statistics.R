# 38_gene_contacts/contact_statistics.R
# In each subset give every focal gene the same total mass. The genomic
# points of a given gene always stay together under chromosome omission.
focal_weights <- function(gene) 1 / tabulate(gene + 1L)[gene + 1L]

# Rank by cumulative weight at smaller values plus half of the mass tied
# at the observation. Equal numerical responses receive the same rank.
weighted_midrank <- function(x, w) {
    level <- match(x, sort(unique(x)))
    mass <- as.vector(rowsum(w, level))
    ((cumsum(mass) - .5 * mass) / sum(mass))[level]
}

# The first row is the full region. Further rows omit one represented
# chromosome each. Sum weighted first and second moments before centering.
chromosome_sums <- function(x, chromosome) {
    chunks <- rowsum(x, chromosome)
    total <- colSums(chunks)
    rbind(total, -sweep(chunks, 2L, total, "-"))
}
contact_correlation <- function(values, chromosome, weight) {
    x <- values[, 1]
    y <- values[, 2]
    z <- values[, 3]
    stats <- cbind(1, x, y, z, x * y, x * z, x^2, y^2, z^2) * weight
    total <- chromosome_sums(stats, chromosome)
    moments <- total / total[, 1]
    mu <- moments[, 2:4]
    variance <- moments[, 7:9] - mu^2
    stopifnot(min(variance) > 0)
    covariance <- moments[, 5:6] - mu[, 1] * mu[, 2:3]
    correlation <- covariance / sqrt(variance[, 1] * variance[, 2:3])
    scaled <- (covariance[, 1] - covariance[, 2]) / sqrt(variance[, 1] * (variance[, 2] + variance[, 3]) / 2)
    cbind(same = correlation[, 1], other = correlation[, 2], gap = correlation[, 1] - correlation[, 2],
          scaled = scaled, sd_same = sqrt(variance[, 2]), sd_other = sqrt(variance[, 3]))
}

# Columns are focal, same, other. Positive differences favor the same gene.
# For an absolute-error tie give half a win to each arm.
contact_estimates <- function(values, chromosome, weight) {
    ranked <- apply(values, 2L, weighted_midrank, w = weight)
    r <- contact_correlation(ranked, chromosome, weight)
    raw <- contact_correlation(values, chromosome, weight)
    same <- abs(values[, 1] - values[, 2])
    other <- abs(values[, 1] - values[, 3])
    win <- .5 + .5 * sign(other - same)
    errors <- chromosome_sums(cbind(1, win, same, other) * weight, chromosome)
    errors <- errors / errors[, 1]
    cbind(rho_same = r[, 1], rho_other = r[, 2], rho_gap = r[, 3], closer = errors[, 2],
          error_same = errors[, 3], error_other = errors[, 4], error_gap = errors[, 4] - errors[, 3],
          scaled_cov = raw[, 4], sd_same = raw[, 5], sd_other = raw[, 6],
          r_same = raw[, 1], r_other = raw[, 2], r_gap = raw[, 3])
}

# A crossed contrast uses disjoint batches at the focal position and both
# partners. Return both assignment matrices, with the same omission order.
cross_batches <- function(values, chromosome, weight, unique_peaks = FALSE) {
    first <- cbind(values[, 1, 1], values[, 2, 2], values[, 3, 2])
    second <- cbind(values[, 1, 2], values[, 2, 1], values[, 3, 1])
    a <- contact_estimates(first, chromosome, weight)
    b <- contact_estimates(second, chromosome, weight)
    if (unique_peaks) {
        stopifnot(max(abs(a[1, 1:2] - cor(first, method = "spearman")[1, 2:3])) < 1e-10,
                  max(abs(b[1, 1:2] - cor(second, method = "spearman")[1, 2:3])) < 1e-10)
    }
    list("1_2" = a, "2_1" = b, mean = (a + b) / 2)
}

# Stabilize the scale of covariances using consistency between adult
# batches. Report corrected correlations only for positive-definite
# covariance matrices in the full data and every chromosome deletion.
repeatable_signal <- function(values, chromosome, weight) {
    a <- values[, , 1]
    b <- values[, , 2]
    products <- do.call(cbind, lapply(1:3, function(i) a[, i] * b))
    sums <- chromosome_sums(cbind(1, a, b, products) * weight, chromosome)
    averages <- sums / sums[, 1]
    covariance <- lapply(seq_len(nrow(averages)), function(i) {
        g <- matrix(averages[i, 8:16], 3, 3, byrow = TRUE) - outer(averages[i, 2:4], averages[i, 5:7])
        (g + t(g)) / 2
    })
    ok <- all(vapply(covariance, function(g) min(eigen(g, symmetric = TRUE, only.values = TRUE)$values) > 0, logical(1)))
    do.call(rbind, lapply(covariance, function(g) {
        row <- c(focal_var = g[1, 1], same_var = g[2, 2], other_var = g[3, 3],
                 same_cov = g[1, 2], other_cov = g[1, 3], cov_gap = g[1, 2] - g[1, 3])
        if (ok) {
            r <- g / sqrt(outer(diag(g), diag(g)))
            row <- c(row, rep_same = r[1, 2], rep_other = r[1, 3], rep_gap = r[1, 2] - r[1, 3])
        }
        row
    }))
}

# Refit all statistics on exactly one set of eligible gene triplets.
# Compare chemical endpoints only on dimensionless statistics.
comparison_metrics <- function(triplets, values, use, include_repeats = TRUE) {
    g <- triplets$focal[use]
    chromosome <- triplets$cc[use]
    if (uniqueN(g) < 40L || uniqueN(chromosome) < 10L) return(NULL)
    w <- focal_weights(g)
    by_mark <- list()
    for (name in names(values)) {
        z <- values[[name]][use, , , drop = FALSE]
        crossed <- cross_batches(z, chromosome, w)$mean
        colnames(crossed)[5:8] <- c("err_same", "err_other", "err_gap", "scaled")
        if (include_repeats) crossed <- cbind(crossed, repeatable_signal(z, chromosome, w))
        by_mark[[name]] <- crossed
    }
    for (pair in list(c("F", "T"), c("H", "T"), c("H", "M"))) {
        if (!all(pair %in% names(by_mark))) next
        a <- by_mark[[pair[1]]]
        b <- by_mark[[pair[2]]]
        shared <- intersect(c("rho_gap", "closer", "r_gap", "scaled", "rep_gap"),
                            intersect(colnames(a), colnames(b)))
        by_mark[[paste(pair, collapse = "-")]] <- a[, shared] - b[, shared]
    }
    by_mark
}
comparison_rows <- function(triplets, metrics, use, population, group) {
    if (is.null(metrics)) return(NULL)
    labels <- data.table(population = population, group = group, rows = sum(use),
                         genes = uniqueN(triplets$focal[use]), chromosomes = uniqueN(triplets$cc[use]))
    rbindlist(lapply(names(metrics), function(key) {
        bounds <- apply(metrics[[key]], 2L, genomic_interval)
        cbind(labels, target = key, data.table(stat = colnames(bounds), value = bounds[1, ],
            lo = bounds[2, ], hi = bounds[3, ]))
    }))
}
