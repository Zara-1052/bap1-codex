# 36_architecture/edge_algebra.R
# A column of the identity matrix selects one measured contact profile.
# A difference of two columns therefore describes a genomic contrast
# without reloading the full contact matrix.
profile_basis <- function(labels) {
    result <- diag(length(labels))
    dimnames(result) <- list(labels, labels)
    result
}
reference_axes <- function(x) {
    pairs <- list(mature = c("B56","B14"), neonatal = c("B14","B0"),
        pre14 = c("B14","B7"), early = c("B21","B14"), late = c("B56","B21"),
        post28 = c("B56","B28"), aged = c("old","B56"), post56 = c("B175","B56"),
        lifelong = c("old","B0"), F_age = c("F56","F14"), diverse = c("D","B14"),
        lowXA = c("B56L","B14L"), highXA = c("B56H","B14H"))
    for (k in c("Astm","Oligm","MLIm","PC2m")) pairs[[k]] <- c(k,"B56")
    for (k in c("Asty","MLIy","PC1y")) pairs[[k]] <- c(k,"B14")
    lapply(pairs, function(p) x[, p[1]] - x[, p[2]])
}
# Compute the measured covariance after optionally subtracting a linear
# projection onto the baseline and other cell types. The final coordinate
# is the intercept, whose crossproduct with itself is the number of edges.
center_products <- function(g) {
    last <- ncol(g)
    g[-last, -last] - outer(g[-last, last], g[last, -last]) / g[last, last]
}
profile_covariance <- function(gram, adjust = NULL) {
    combined <- apply(gram, c(2,3), sum)
    centered <- center_products(combined)
    if (!is.null(adjust)) {
        projected <- centered %*% adjust
        moment <- crossprod(adjust, projected)
        s <- svd(moment)
        use <- which(s$d > 1e-15 * max(s$d))
        inverse <- s$v[, use, drop = FALSE] %*% (t(s$u[, use, drop = FALSE]) / s$d[use])
        centered <- centered - projected %*% inverse %*% t(projected)
    }
    centered / combined[nrow(combined), ncol(combined)]
}
omit_chromosome <- function(keys, chromosome) {
    keys %/% 19L != chromosome - 1L & keys %% 19L != chromosome - 1L
}

# Group means and expected sampling variance of each mean across edges.
# For three libraries, sum the three squared deviations and divide by
# 3 × (3 − 1). A coefficient of zero contributes no sampling variance.
group_basis <- function(x, libraries, size = 3L) {
    groups <- split(libraries, rep(seq_len(length(libraries) / size), each = size))
    sampled <- lapply(groups, function(g) x[, g, drop = FALSE])
    mean <- do.call(cbind, lapply(sampled, rowMeans))
    deviations <- lapply(sampled, function(m) m - rowMeans(m))
    list(groups = groups, sample = sampled, means = mean, deviations = deviations)
}
mean_variance <- function(groups, covariance) {
    vapply(groups$deviations, function(z) {
        sum(z * (covariance %*% z)) / (ncol(z) * (ncol(z) - 1))
    }, 0)
}
