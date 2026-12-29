# The two-column PC1 baseline has duplicate and near-duplicate input rows.
# Last-bit differences in the standardized design and prediction change
# rank ties. Keep the source operation order and check it against the
# independent native Cholesky calculation in 32k on every training set.
# Only the arithmetic kernels use NumPy and SciPy.
pc_ridge <- function(x, y, train, test) {
    np <- reticulate::import("numpy", convert = FALSE)
    la <- reticulate::import("scipy.linalg", convert = FALSE)
    packed <- function(m) np$ascontiguousarray(m, dtype = "float64")
    column_sum <- function(m) array_from_file(np$sum(packed(m), axis = 0L))
    dot <- function(a, b) array_from_file(np$matmul(a, b))

    a <- x[train, , drop = FALSE]
    b <- x[test, , drop = FALSE]
    n <- length(train)
    center <- column_sum(a) / n
    centered <- sweep(a, 2L, center)
    variance <- (column_sum(centered^2) - column_sum(centered)^2 / n) / n
    epsilon <- .Machine$double.eps
    constant <- variance <= n * epsilon * variance + (n * center * epsilon)^2
    scale <- sqrt(variance)
    scale[constant] <- 1
    a <- sweep(centered, 2L, scale, "/")
    b <- sweep(sweep(b, 2L, center), 2L, scale, "/")
    a[] <- pmax(-6, pmin(6, a))
    b[] <- pmax(-6, pmin(6, b))

    # The intercept is unpenalized. Recenter the clipped training data.
    after <- column_sum(a) / n
    average <- as.numeric(reticulate::py_to_r(np$sum(packed(y[train])))) / n
    z <- packed(sweep(a, 2L, after))
    g <- dot(z$T, z)
    diag(g) <- diag(g) + .02 * n
    rhs <- dot(z$T, packed(matrix(y[train] - average, ncol = 1L)))
    beta <- as.numeric(array_from_file(la$solve(packed(g), packed(rhs), assume_a = "pos")))
    intercept <- average - as.numeric(reticulate::py_to_r(np$matmul(packed(after), packed(beta))))
    estimate <- dot(packed(b), packed(beta)) + intercept
    native <- fit_promoter(x, y, train, test, "ridge")
    stopifnot(max(abs(beta - native$coefficients)) <= 1e-9, max(abs(estimate - native$prediction)) <= 1e-9)
    list(coefficients = beta, prediction = estimate)
}
