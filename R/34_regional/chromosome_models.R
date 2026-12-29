# 34_regional/chromosome_models.R
# Fit a family of ridge models with entirely held-out chromosomes.
# Reused for promoter orientation, regional DNA and partner comparisons.
source("32_promoters/prediction_error.R")
setDTthreads(1L)
# Single-predictor fits map repeated PC1 or rank values to very similar
# forecasts. Changing summation order can split a tie and change Spearman
# rho. Preserve the matrix layout at each reduction in these comparisons.
# Native R and the original NumPy numerical kernels evaluate the same
# regression defined below. No rescaling, model or fold is chosen in Python.
ridge_moments <- function(x, y, numerical_order, held = FALSE) {
    if (numerical_order == "R") {
        return(list(sx = colSums(x), sy = colSums(y), gram = crossprod(x), rhs = crossprod(x, y)))
    }
    np <- reticulate::import("numpy", convert = FALSE)
    # The full input is ordered by columns. Taking individual rows for a
    # withheld chromosome produces a matrix ordered by rows instead.
    pack <- if (held) np$ascontiguousarray else np$asfortranarray
    a <- pack(x)
    b <- pack(y)
    list(sx = array_from_file(np$sum(a, axis = 0L)), sy = array_from_file(np$sum(b, axis = 0L)),
         gram = array_from_file(np$matmul(a$T, a)), rhs = array_from_file(np$matmul(a$T, b)))
}

# Inputs are a row-aligned table with a chromosome field, a named list
# of predictor names and a matrix of outcomes. The returned matrices
# keep input order. Never use the withheld mean or SD for scaling.
chromosome_predictions <- function(data, models, outcomes, penalty = .02, numerical_order = "R") {
    stopifnot(numerical_order %in% c("R", "release"))
    if (numerical_order == "release") np <- reticulate::import("numpy", convert = FALSE)
    fields <- unique(unlist(models, use.names = FALSE))
    x <- as.matrix(data[, ..fields])
    y <- as.matrix(outcomes)
    storage.mode(x) <- storage.mode(y) <- "double"
    stopifnot(nrow(x) == nrow(y), all(is.finite(x)), all(is.finite(y)))
    columns <- lapply(models, function(model) match(model, fields))
    all_rows <- ridge_moments(x, y, numerical_order)
    predicted <- lapply(models, function(m) matrix(NA_real_, nrow(y), ncol(y), dimnames = dimnames(y)))
    chromosomes <- sort(unique(data$chrom), method = "radix")
    largest <- names(models)[which.max(lengths(models))]
    for (ch in chromosomes) {
        hold <- data$chrom == ch
        n <- sum(!hold)
        a <- x[hold, , drop = FALSE]
        b <- y[hold, , drop = FALSE]
        withheld <- ridge_moments(a, b, numerical_order, held = TRUE)
        mx <- (all_rows$sx - withheld$sx) / n
        my <- (all_rows$sy - withheld$sy) / n
        # Training-only crossproducts, centered by their training means.
        gram <- all_rows$gram - withheld$gram - n * outer(mx, mx)
        rhs <- all_rows$rhs - withheld$rhs - n * outer(mx, my)
        keep <- diag(gram) > 1e-7
        # In original units the penalty scales by each centered sum of
        # squares. This equals alpha = penalty * n on standardized columns.
        ridge <- gram
        diag(ridge) <- diag(gram) + penalty * diag(gram)
        for (name in names(columns)) {
            j <- columns[[name]]
            j <- j[keep[j]]
            # In a zero-count RNA cohort a model using only local RNA
            # can lose every predictor. Retain the training mean alone.
            if (!length(j)) {
                predicted[[name]][hold, ] <- matrix(rep(my, each = sum(hold)), nrow = sum(hold))
                next
            }
            g <- ridge[j, j, drop = FALSE]
            v <- rhs[j, , drop = FALSE]
            held_x <- sweep(a[, j, drop = FALSE], 2L, mx[j])
            if (numerical_order == "R") {
                beta <- solve(g, v)
                shift <- held_x %*% beta
            } else {
                beta <- np$linalg$solve(np$ascontiguousarray(g), np$ascontiguousarray(v))
                shift <- array_from_file(np$matmul(np$asfortranarray(held_x), beta))
            }
            fitted <- sweep(shift, 2L, my, "+")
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
regional_accuracy <- function(data, outcomes, models, comparisons, numerical_order = "R") {
    observed <- as.matrix(data[, unname(outcomes), with = FALSE])
    colnames(observed) <- names(outcomes)
    values <- chromosome_predictions(data, models, observed, numerical_order = numerical_order)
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
