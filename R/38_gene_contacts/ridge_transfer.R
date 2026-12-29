# 38_gene_contacts/ridge_transfer.R
# Training data determine centering, scaling and the unpenalized intercept.
# Targets may be the other DNA batch or the same batch. The caller specifies
# both the response matrix and the hold-out chromosome.

# Return a Cholesky ridge solution on standardized training features.
# The penalty is 0.02 times the total training weight. Scaling uses the
# population SD, matching the original weighted standardized regression.
standardized_ridge <- function(x, y, train, weights = rep(1, nrow(x)), penalty = .02) {
    a <- x[train, , drop = FALSE]
    b <- y[train, , drop = FALSE]
    w <- weights[train]
    center <- colSums(a * w) / sum(w)
    centered <- sweep(a, 2, center, "-")
    scale <- sqrt(colSums(centered^2 * w) / sum(w))
    scale[scale == 0] <- 1
    u <- sweep(centered, 2, scale, "/")
    outcome <- colSums(b * w) / sum(w)
    v <- sweep(b, 2, outcome, "-")
    gram <- crossprod(u, u * w)
    diag(gram) <- diag(gram) + penalty * sum(w)
    r <- chol(gram)
    coefficients <- backsolve(r, forwardsolve(t(r), crossprod(u, v * w)))
    held <- sweep(sweep(x[!train, , drop = FALSE], 2, center, "-"), 2, scale, "/")
    prediction <- sweep(held %*% coefficients, 2, outcome, "+")
    list(prediction = prediction, intercept = outcome, center = center, scale = scale,
         coefficients = coefficients, alpha = penalty * sum(w))
}

# Use one output row per observation. Each row receives its prediction
# from the model fitted to the other 18 chromosomes.
leave_chromosome_out <- function(x, y, chromosome, penalty = .02) {
    residual <- matrix(NA_real_, nrow(y), ncol(y), dimnames = dimnames(y))
    models <- list()
    for (ch in autosomes) {
        train <- chromosome != ch
        fit <- standardized_ridge(x, y, train, penalty = penalty)
        residual[!train, ] <- y[!train, ] - fit$prediction
        models[[ch]] <- fit[c("intercept", "center", "scale", "coefficients", "alpha")]
    }
    stopifnot(all(is.finite(residual)))
    baseline <- sweep(y, 2, colMeans(y), "-")
    q2 <- 1 - colSums(residual^2) / colSums(baseline^2)
    list(residual = residual, q2 = q2, models = models)
}

# For transfer across DNA batches all nested models share the training
# observations. Subtract the held-out chromosome's cross-products before
# centering. Add the equivalent diagonal penalty on the unscaled features.
transfer_predictions <- function(x, terms, y, chromosome, weights, penalty = .02) {
    all <- cbind(1, x, y)
    sums <- lapply(1:19, function(ch) {
        i <- chromosome == ch
        crossprod(all[i, , drop = FALSE], all[i, , drop = FALSE] * weights[i])
    })
    full <- Reduce("+", sums)
    predictions <- setNames(lapply(terms, function(k) matrix(NA_real_, nrow(y), ncol(y))), names(terms))
    coefficients <- list()
    independent <- list()
    for (ch in 1:19) {
        training <- full - sums[[ch]]
        test <- chromosome == ch
        mu <- training[1, -1] / training[1, 1]
        cov <- training[-1, -1] / training[1, 1] - outer(mu, mu)
        outcomes <- ncol(x) + seq_len(ncol(y))
        for (name in names(terms)) {
            columns <- match(terms[[name]], colnames(x))
            included <- columns[diag(cov)[columns] > 1e-10]
            variance <- cov[included, included, drop = FALSE]
            diag(variance) <- diag(variance) * (1 + penalty)
            beta <- solve(variance, cov[included, outcomes, drop = FALSE])
            centered <- sweep(x[test, included, drop = FALSE], 2L, mu[included], "-")
            result <- sweep(centered %*% beta, 2L, mu[outcomes], "+")
            predictions[[name]][test, ] <- result
            coefficients[[paste(ch, name)]] <- list(held_out = ch, predictor = name, mean = mu,
                                                     kept = colnames(x)[included], coefficients = beta)
            # The first held-out chromosome also gets a direct fit on
            # standardized inputs, avoiding subtraction of large moments.
            if (ch == 1L) {
                fit <- standardized_ridge(x[, included, drop = FALSE], y, !test, weights, penalty)
                error <- max(abs(result - fit$prediction))
                if (error > 1e-6) stop("Independent ridge check differs for ", name, " by ", error)
                independent[[name]] <- data.table(model = name, first_chr_max = error, training_mass = sum(weights[!test]))
            }
        }
    }
    list(predictions = predictions, coefficients = coefficients, checks = rbindlist(independent))
}
