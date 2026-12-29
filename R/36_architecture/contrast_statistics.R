# 36_architecture/contrast_statistics.R
# Contrasts apply after averaging biological replicates within each group.
# The internal P13 label always denotes the early genotype comparison.
# Export it as "early" in tables spanning assays measured at different ages.
source("36_architecture/measurement_tables.R")
source("32_promoters/prediction_error.R")
four_groups <- rbind(
    controlAge = c(-1, 0, 1, 0),
    mutAge = c(0, -1, 0, 1),
    P13 = c(-1, 1, 0, 0),
    adult = c(0, 0, -1, 1),
    interaction = c(1, -1, -1, 1),
    mean_age = c(-.5, -.5, .5, .5)
)
colnames(four_groups) <- c("early_control","early_mutant","adult_control","adult_mutant")
assay_contrasts <- function(groups) {
    if (length(groups) == 4L) return(four_groups)
    stopifnot(length(groups) == 2L)
    rbind(adult = c(-1, 1))
}
early_label <- function(x) ifelse(x == "P13", "early", x)
split_hic <- function(x) {
    stopifnot(ncol(x) == 12L)
    lapply(0:3, function(i) x[, i * 3L + 1:3, drop = FALSE])
}
group_means <- function(groups) do.call(cbind, lapply(groups, rowMeans))
# Tied rank contrasts depend on the order of floating-point additions.
# Reproduce the original three-library sum in binary64 before applying
# each contrast. R's rowMeans uses extra precision on this platform.
hic_contrasts <- function(y, subset_rows = FALSE) {
    means <- vapply(split_hic(y), function(g) (g[, 1L] + g[, 2L] + g[, 3L]) / 3, numeric(nrow(y)))
    if (is.null(dim(means))) means <- matrix(means, nrow = nrow(y))
    if (!subset_rows) {
        return(vapply(rownames(four_groups), function(k) drop(means %*% four_groups[k, ]), numeric(nrow(y))))
    }
    # Selecting rows changed the matrix to row-major layout. The order
    # of a four-term dot product matters for near-equal interactions.
    np <- reticulate::import("numpy", convert = FALSE)
    by_row <- np$ascontiguousarray(means)
    vapply(rownames(four_groups), function(k) array_from_file(np$matmul(by_row, np$array(four_groups[k, ]))),
           numeric(nrow(y)))
}

# Preserve the pairwise reduction order of the original column sums
# for tied ranks. The centering and population denominator are explicit.
ordered_means <- function(values, subset_rows = FALSE) {
    np <- reticulate::import("numpy", convert = FALSE)
    x <- if (subset_rows) np$ascontiguousarray(values, dtype = "float64") else np$asfortranarray(values, dtype = "float64")
    array_from_file(np$sum(x, axis = 0L)) / nrow(values)
}
rank_scale <- function(x) {
    column <- is.null(dim(x))
    x <- as.matrix(x)
    centered <- sweep(x, 2L, ordered_means(x), "-")
    result <- sweep(centered, 2L, sqrt(ordered_means(centered^2)), "/")
    if (column) c(result) else result
}

# A Welch interval measures uncertainty over libraries. The minimum
# and maximum show the effects of using just one library per group.
welch_contrast <- function(samples, coefficients) {
    stopifnot(length(samples) == length(coefficients))
    n <- lengths(samples)
    stopifnot(all(n >= 2))
    averages <- vapply(samples, mean, 0)
    variance <- vapply(samples, var, 0)
    pieces <- coefficients^2 * variance / n
    se <- sqrt(sum(pieces))
    df <- sum(pieces)^2 / sum(pieces^2 / (n - 1))
    estimate <- sum(coefficients * averages)
    half_width <- se * qt(.975, df)
    limits <- vapply(seq_along(samples), function(i) range(coefficients[i] * samples[[i]]), numeric(2))
    data.table(estimate, se, lo = estimate - half_width, hi = estimate + half_width, df,
               rep_min = sum(limits[1, ]), rep_max = sum(limits[2, ]))
}
library_intervals <- function(samples, contrasts = assay_contrasts(samples)) {
    rbindlist(lapply(rownames(contrasts), function(key) {
        interval <- welch_contrast(samples, contrasts[key, ])
        cbind(interval, contrast = key)
    }))
}

# At each Hi-C age choose any three of six libraries as mutants. The
# assignment test targets no genotype effect in either group. The 400
# possible differences do not test equality of two nonzero effects.
assignment_fractions <- function(values) {
    stopifnot(length(values) == 12L)
    choices <- combn(6L, 3L)
    weights <- t(apply(choices, 2L, function(i) ifelse(1:6 %in% i, 1/3, -1/3)))
    early <- drop(weights %*% values[1:6])
    adult <- drop(weights %*% values[7:12])
    tail_fraction <- function(stats) mean(abs(stats) >= abs(stats[1]) - 1e-11)
    c(P13 = tail_fraction(early), adult = tail_fraction(adult),
      interaction = tail_fraction(outer(adult, early, "-")))
}
population_sd <- function(x) sqrt(mean((x - mean(x))^2))
adjust_profile <- function(x, covariates = NULL) {
    if (is.null(covariates)) {
        if (is.null(dim(x))) return(x - mean(x))
        return(sweep(x, 2L, colMeans(x), "-"))
    }
    fit <- qr(cbind(1, covariates))
    qr.resid(fit, x)
}
projection_slope <- function(x, y) {
    centered <- x - mean(x)
    drop(crossprod(centered, y) / sum(centered^2))
}

# Keep chromosome sampling separate from library variation. Conditional
# on the full genomic residuals, refit the intercept and slope on 4,000
# multinomial samples of entire chromosomes and on each omission.
regional_slopes <- function(chrom, x, y, draws = chromosome_draws(chrom, 4000L, 735L)) {
    groups <- match(chrom, colnames(draws))
    n <- ncol(draws)
    stopifnot(!anyNA(groups), length(unique(groups)) == n)
    totals <- function(value) rowsum(value, groups, reorder = TRUE)
    sizes <- tabulate(groups, n)
    sx <- totals(x)
    sy <- totals(y)
    sxy <- totals(y * x)
    sxx <- totals(x^2)
    fit <- function(weights) {
        average <- as.vector(weights %*% sx) / as.vector(weights %*% sizes)
        covariance <- weights %*% sxy - average * (weights %*% sy)
        variance <- as.vector(weights %*% sxx) - average * as.vector(weights %*% sx)
        covariance / variance
    }
    estimates <- fit(draws)
    omitted <- fit(1 - diag(n))
    bounds <- apply(estimates, 2L, quantile, probs = c(.025, .975), names = FALSE)
    data.table(chr_lo = bounds[1L, ], chr_hi = bounds[2L, ],
            leave_chr_min = apply(omitted, 2, min), leave_chr_max = apply(omitted, 2, max))
}

# Fit an independent slope in each Hi-C library. Compute the genomic
# correlations of the six group contrasts separately. Subtracting the
# average sampling variance can give a negative exploratory estimate.
hic_projection <- function(x, y, chrom, covariates = NULL, spatial = FALSE, subset_rows = FALSE,
                           tied_design = FALSE) {
    if (is.null(covariates)) {
        x <- x - ordered_means(as.matrix(x))
        y <- sweep(y, 2L, ordered_means(y, subset_rows), "-")
    } else if (tied_design || all(covariates == 0 | covariates == 1)) {
        # Chromosome-only and discrete boundary fits retain exact ties.
        # Use the original SVD least-squares kernel before ranking them.
        np <- reticulate::import("numpy", convert = FALSE)
        design <- np$asfortranarray(cbind(1, covariates))
        remove_covariates <- function(a) {
            beta <- np$linalg$lstsq(design, np$asfortranarray(a), rcond = NULL)[[0L]]
            a - array_from_file(np$matmul(design, beta))
        }
        x <- remove_covariates(x)
        y <- remove_covariates(y)
    } else {
        x <- adjust_profile(x, covariates)
        y <- adjust_profile(y, covariates)
    }
    slopes <- projection_slope(x, y)
    estimates <- library_intervals(split(slopes, rep(1:4, each = 3L)))
    delta <- hic_contrasts(y, subset_rows)
    stopifnot(max(abs(estimates$estimate - projection_slope(x, delta))) < 1e-7)
    variance <- vapply(split_hic(y), function(g) mean(rowSums((g - rowMeans(g))^2) / 2) / 3, 0)
    noise <- drop((four_groups^2) %*% variance)
    permutations <- assignment_fractions(slopes)
    x_sd <- population_sd(x)
    estimates[, `:=`(n = length(x), perm = unname(permutations[contrast]),
       pearson = drop(cor(x, delta)), spearman = drop(cor(x, delta, method = "spearman")),
       x_sd = x_sd, y_sd = apply(delta, 2L, population_sd), effect_per_sd = estimate * x_sd,
       variance_minus_noise = apply(delta, 2L, population_sd)^2 - noise)]
    if (spatial) estimates <- cbind(estimates, regional_slopes(chrom, x, delta))
    list(contrasts = estimates, slopes = slopes)
}
