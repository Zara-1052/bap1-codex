# 34_regional/chromosome_models.R
# Fit a family of ridge models with entirely held-out chromosomes.
# Reused for promoter orientation, regional DNA and partner comparisons.
source("32_promoters/prediction_error.R")
setDTthreads(1L)
# Inputs are a row-aligned table with a chromosome field, a named list
# of predictor names and a matrix of outcomes. The returned matrices
# keep input order. Never use the withheld mean or SD for scaling.
chromosome_predictions <- function(data, models, outcomes, penalty = .02) {
    fields <- unique(unlist(models, use.names = FALSE))
    x <- as.matrix(data[, ..fields])
    y <- as.matrix(outcomes)
    storage.mode(x) <- storage.mode(y) <- "double"
    stopifnot(nrow(x) == nrow(y), all(is.finite(x)), all(is.finite(y)))
    columns <- lapply(models, function(model) match(model, fields))
    x_sum <- colSums(x)
    y_sum <- colSums(y)
    gram_all <- crossprod(x)
    cross_all <- crossprod(x, y)
    predicted <- lapply(models, function(m) matrix(NA_real_, nrow(y), ncol(y), dimnames = dimnames(y)))
    chromosomes <- sort(unique(data$chrom), method = "radix")
    largest <- names(models)[which.max(lengths(models))]
    for (ch in chromosomes) {
        hold <- data$chrom == ch
        n <- sum(!hold)
        a <- x[hold, , drop = FALSE]
        b <- y[hold, , drop = FALSE]
        mx <- (x_sum - colSums(a)) / n
        my <- (y_sum - colSums(b)) / n
        # Training-only crossproducts, centered by their training means.
        gram <- gram_all - crossprod(a) - n * outer(mx, mx)
        rhs <- cross_all - crossprod(a, b) - n * outer(mx, my)
        keep <- diag(gram) > 1e-7
        # In original units the penalty scales by each centered sum of
        # squares. This equals alpha = penalty * n on standardized columns.
        ridge <- gram
        diag(ridge) <- diag(gram) + penalty * diag(gram)
        for (name in names(columns)) {
            j <- columns[[name]]
            j <- j[keep[j]]
            beta <- solve(ridge[j, j, drop = FALSE], rhs[j, , drop = FALSE])
            fitted <- sweep(sweep(a[, j, drop = FALSE], 2L, mx[j]) %*% beta, 2L, my, "+")
            predicted[[name]][hold, ] <- fitted
            if (ch == chromosomes[1] && name == largest) {
                # Verify the shortcut against a complete training matrix.
                train <- x[!hold, j, drop = FALSE]
                center <- colMeans(train)
                train <- sweep(train, 2L, center)
                sd <- sqrt(colMeans(train^2))
                train <- sweep(train, 2L, sd, "/")
                test <- sweep(sweep(a[, j, drop = FALSE], 2L, center), 2L, sd, "/")
                g <- crossprod(train)
                diag(g) <- diag(g) + n * penalty
                direct <- solve(g, crossprod(train, sweep(y[!hold, , drop = FALSE], 2L, my)))
                difference <- max(abs(sweep(test %*% direct, 2L, my, "+") - fitted))
                if (difference > 1e-7) stop("Standardization mismatch at ", ch, " in ", name, " by ", difference)
            }
        }
    }
    stopifnot(all(vapply(predicted, function(x) all(is.finite(x)), TRUE)))
    predicted
}

# Retain estimates before computing correlation or error. Both the
# forecast and bootstrap use exactly the same population of chromosomes.
regional_accuracy <- function(data, outcomes, models, comparisons) {
    observed <- as.matrix(data[, unname(outcomes), with = FALSE])
    colnames(observed) <- names(outcomes)
    values <- chromosome_predictions(data, models, observed)
    metrics <- gains <- errors <- list()
    weights <- chromosome_draws(data$chrom)
    for (j in seq_along(outcomes)) {
        name <- names(outcomes)[j]
        predictions <- as.data.table(lapply(values, function(x) x[, j]))
        predictions[, c("chrom", "y") := .(data$chrom, observed[, j])]
        metrics[[name]] <- rbindlist(lapply(names(models), function(model) {
            y <- predictions$y
            yhat <- predictions[[model]]
            data.table(outcome = name, model, n = length(y), q2 = prediction_q2(y, yhat),
                       rho = cor(y, yhat, method = "spearman"))
        }))
        support <- compare_predictions(predictions, comparisons, weights)
        gains[[name]] <- cbind(support$changes, outcome = name)
        errors[[name]] <- cbind(support$chromosomes, outcome = name)
    }
    list(metrics = rbindlist(metrics), changes = rbindlist(gains),
         errors = rbindlist(errors), predicted = values, draws = weights)
}
