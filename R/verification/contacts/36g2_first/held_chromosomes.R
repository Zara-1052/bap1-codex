# 36_architecture/held_chromosomes.R
# Standardize the predictors on the training chromosomes only. The ridge
# penalty is fixed, with no tuning or penalty on the intercept. Return
# out-of-sample predictions and the centers, scales and fitted coefficients
# so one region's prediction can be reconstructed without refitting.
source("32_promoters/prediction_error.R")
ridge_by_chromosome <- function(y, x, chromosome, penalty = 25) {
    stopifnot(all(is.finite(c(x, y))), nrow(x) == length(y), nrow(x) == length(chromosome))
    prediction <- rep(NA_real_, length(y))
    coefficients <- list()
    for (ch in sort(unique(chromosome), method = "radix")) {
        test <- chromosome == ch
        train <- !test
        center <- colMeans(x[train, , drop = FALSE])
        centered <- sweep(x[train, , drop = FALSE], 2L, center, "-")
        scale <- sqrt(colMeans(centered^2))
        scale[scale == 0] <- 1
        a <- sweep(centered, 2L, scale, "/")
        b <- sweep(sweep(x[test, , drop = FALSE], 2L, center, "-"), 2L, scale, "/")
        intercept <- mean(y[train])
        gram <- crossprod(a)
        diag(gram) <- diag(gram) + penalty
        slopes <- drop(solve(gram, crossprod(a, y[train] - intercept)))
        prediction[test] <- intercept + drop(b %*% slopes)
        coefficients[[ch]] <- data.table(held = ch, variable = colnames(x), center, scale, intercept,
                                        coefficient = as.numeric(slopes), n_train = sum(train))
    }
    stopifnot(!anyNA(prediction))
    list(prediction = prediction, coefficients = rbindlist(coefficients))
}

# The historical nonlinear sensitivity uses the same specialized
# histogram tree solver and settings. Here R selects outcomes, inputs
# and folds, then computes prediction errors from the held-out rows.
boost_by_chromosome <- function(y, x, chromosome) {
    stopifnot(all(is.finite(c(x, y))))
    Sys.setenv(OMP_NUM_THREADS = "1", JOBLIB_MULTIPROCESSING = "0")
    estimator <- reticulate::import("sklearn.ensemble", convert = FALSE)$HistGradientBoostingRegressor
    np <- reticulate::import("numpy", convert = FALSE)
    prediction <- rep(NA_real_, length(y))
    for (ch in sort(unique(chromosome), method = "radix")) {
        test <- chromosome == ch
        fit <- estimator(max_iter = 80L, max_leaf_nodes = 7L, min_samples_leaf = 40L,
                         learning_rate = .07, l2_regularization = 1, early_stopping = FALSE,
                         random_state = 3321L)
        fit$fit(np$ascontiguousarray(x[!test, , drop = FALSE]), np$array(y[!test]))
        prediction[test] <- array_from_file(fit$predict(np$ascontiguousarray(x[test, , drop = FALSE])))
    }
    stopifnot(!anyNA(prediction))
    list(prediction = prediction, coefficients = NULL)
}

# Summarize a nested comparison with the global mean of the outcome
# retained as the reference error on every chromosome resample.
prediction_gain <- function(y, chromosome, loss_old, loss_new, draws) {
    index <- match(chromosome, colnames(draws))
    stopifnot(!anyNA(index))
    squared <- (y - mean(y))^2
    saved <- as.vector(rowsum(loss_old - loss_new, index, reorder = TRUE))
    total <- as.vector(rowsum(squared, index, reorder = TRUE))
    boot <- as.vector(draws %*% saved) / as.vector(draws %*% total)
    range <- quantile(boot, c(.025, .975), names = FALSE)
    data.table(Q2 = 1 - sum(loss_new) / sum(squared), gain = sum(saved) / sum(squared),
               chr_lo = range[1L], chr_hi = range[2L], n_better = sum(saved > 0))
}
