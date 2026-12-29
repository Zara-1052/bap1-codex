# 66_noncg/chromosome_prediction.R
# Linear prediction and chromosome jackknife calculations used in the
# original, alternative and pooled-assay regressions.
source("shared/formats.R")
# Cross-fit ordinary least squares in five folds. Optionally demean all
# responses and predictors in blocks containing at least two observations.
# The within-block task uses the known outcome mean of each block and is
# therefore a local contrast, not an absolute out-of-sample forecast.
crossfit_genome <- function(d, models, target, within = 0L) {
    columns <- sort(unique(unlist(models, use.names = FALSE)), method = "radix")
    x <- as.matrix(d[, ..columns])
    storage.mode(x) <- "double"
    y <- as.numeric(d[[target]])
    stopifnot(all(is.finite(x)), all(is.finite(y)))
    if (within > 0L) {
        block <- d$chrom * 1e6 + d$start %/% within
        index <- match(block, unique(block))
        n <- tabulate(index)
        stopifnot(min(n) >= 2L)
        averages <- rowsum(cbind(y, x), index, reorder = FALSE) / n
        x <- x - averages[index,-1,drop = FALSE]
        y <- y - averages[index,1]
    }

    # Use the original BLAS accumulation order and pivoted LAPACK solver.
    # R defines the training and test rows, column scaling and cutoffs.
    np <- reticulate::import("numpy", convert = FALSE)
    la <- reticulate::import("scipy.linalg", convert = FALSE)
    packed <- function(x) np$ascontiguousarray(x, dtype = "float64")
    sums <- function(a) array_from_file(np$sum(packed(a),axis = 0L))
    predicted <- setNames(lapply(models, function(cols) rep(NA_real_, nrow(x))), names(models))
    audit <- list()
    for (fold in 0:4) {
        test <- which(d$fold5 == fold)
        train <- which(d$fold5 != fold)
        stopifnot(!length(intersect(d$chrom[test],d$chrom[train])))
        if (!length(test)) next
        a <- x[train, , drop = FALSE]
        location <- sums(a) / length(train)
        centered <- sweep(a,2L,location)
        spread <- sqrt(sums(centered^2) / length(train))
        spread[spread < 1e-10] <- 1
        standardized <- packed(sweep(centered, 2L, spread, "/"))
        held <- sweep(sweep(x[test, , drop = FALSE], 2L, location),2L,spread,"/")
        y_mean <- as.numeric(reticulate::py_to_r(np$sum(packed(y[train])))) / length(train)
        gram <- array_from_file(np$matmul(standardized$T, standardized))
        rhs <- array_from_file(np$matmul(standardized$T,packed(y[train] - y_mean)))
        audit[[fold + 1L]] <- list(columns = columns, mean = location, sd = spread, response_mean = y_mean,
                                  test_chromosomes = unique(d$chrom[test]), fits = list())
        for (name in names(models)) {
            j <- match(models[[name]],columns)
            # The original OLS removes near-collinear directions at 1e-10
            # in the training crossproduct, not in the design itself.
            fit <- la$lstsq(packed(gram[j,j,drop = FALSE]), packed(rhs[j]), cond = 1e-10, lapack_driver = "gelsy")
            beta <- array_from_file(fit[[0L]])
            names(beta) <- columns[j]
            predicted[[name]][test] <- y_mean + as.vector(held[,j,drop = FALSE] %*% beta)
            audit[[fold + 1L]]$fits[[name]] <- list(rank = reticulate::py_to_r(fit[[2L]]), beta = beta)
        }
    }
    stopifnot(all(vapply(predicted, function(x) all(is.finite(x)), TRUE)))
    list(y = y, predicted = predicted, audit = audit)
}

# For each prediction report variance explained about one pooled mean.
# Delete one chromosome from the test data without refitting the model.
# Recenter the outcome mean after each omission.
prediction_stats <- function(y, predictions, chrom, comparisons, metadata, ranks = FALSE) {
    by_chromosome <- function(values) {
        total <- numeric(19L)
        group <- rowsum(values,chrom)
        total[as.integer(rownames(group))] <- group[,1]
        total
    }
    n <- tabulate(chrom,19L)
    present <- n > 0L
    stopifnot(sum(present) >= 2L, sum(n) == length(y))
    sum_y <- by_chromosome(y)
    squares <- by_chromosome(y^2)
    denominator <- sum((y - mean(y))^2)
    omitted <- sum(squares) - squares - (sum(sum_y) - sum_y)^2 / (length(y) - n)
    errors <- lapply(predictions, function(x) by_chromosome((x - y)^2))
    models <- rbindlist(lapply(names(predictions), function(name) {
        err <- sum(errors[[name]])
        x <- predictions[[name]]
        cbind(metadata, data.table(model = name, n = length(y), R2 = 1 - err / denominator,
                 rmse = sqrt(err / length(y)), pearson = cor(y,x), rho = if (ranks) cor(y,x,method = "spearman") else NA_real_))
    }))
    gain <- rbindlist(lapply(seq_len(nrow(comparisons)), function(i) {
        a <- comparisons$smaller[i]
        b <- comparisons$larger[i]
        save <- errors[[a]] - errors[[b]]
        observed <- sum(save) / denominator
        jack <- ((sum(save) - save) / omitted)[present]
        se <- sqrt((length(jack) - 1) * mean((jack - mean(jack))^2))
        cbind(metadata, data.table(smaller = a, larger = b, n = length(y), R2_gain = observed,
              relative_mse_gain = sum(save) / sum(errors[[a]]), n_chr_win = sum(save > 0),
              min_leave_chr = min(jack), max_leave_chr = max(jack), jack_se = se,
              jack_low = observed - 1.96 * se, jack_high = observed + 1.96 * se))
    }))
    list(summary = models, gain = gain, size = n, squared_errors = errors, omitted_variance = omitted)
}
