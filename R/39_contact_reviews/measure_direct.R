# 39_contact_reviews/measure_direct.R
# Direct checks of the grouped contact estimates. Enumerate the actual
# full rectangles and include every zero-count pixel in the comparison.
source("32_promoters/cooler.R")

# Read all rows anchored in the first chromosome and restrict the other
# endpoint explicitly. The source Cooler stores the upper triangle only.
dense_tile <- function(map, index, first, second) {
    a <- match(first,index$chromosomes)
    b <- match(second,index$chromosomes)
    stopifnot(a <= b)
    lower <- index$offsets[a]
    upper <- index$offsets[a+1L]
    row <- read_pixels(map,index,lower,upper)
    start <- index$offsets[b]
    end <- index$offsets[b+1L]
    selected <- which(row$b >= start & row$b < end)
    tile <- matrix(0, upper - lower, end - start)
    x <- row$a[selected] - lower + 1L
    y <- row$b[selected] - start + 1L
    tile[cbind(x,y)] <- row$n[selected]
    tile
}

# Given an explicit list of eligible pixels, fit the log-linear
# expectation by minimizing its dual. Eliminate the separation factors
# using their measured totals. A and B enter the gradient symmetrically.
fit_dual <- function(i, j, value, n) {
    sum_by <- function(x, index) {
        grouped <- rowsum(x, index, reorder = FALSE)
        total <- numeric(n)
        total[as.integer(rownames(grouped))] <- grouped[,1L]
        total
    }
    gap <- j - i
    total <- sum_by(value, gap)
    present <- total > 0
    row <- sum_by(value,i) + sum_by(value,j)
    ok <- row[i] > 0 & row[j] > 0 & present[gap]
    a <- i[ok]
    b <- j[ok]
    d <- gap[ok]
    expected <- function(beta) {
        product <- exp(beta[a] + beta[b])
        denominator <- sum_by(product, d)
        estimate <- product * (total[d] / denominator[d])
        list(value = estimate, denominator = denominator)
    }
    # Reuse only the loss and gradient evaluated at identical parameters
    # within this fit. Computing them together requires one full traversal.
    cache <- new.env(parent = emptyenv())
    evaluate <- function(beta) {
        if (!identical(cache$beta, beta)) {
            fit <- expected(beta)
            cost <- sum(log(fit$denominator[present]) * total[present]) - sum(beta * row)
            gradient <- sum_by(fit$value,a) + sum_by(fit$value,b) - row
            cache$last <- list(cost = cost, gradient = gradient)
            cache$beta <- beta + 0
        }
        cache$last
    }
    # factr × machine epsilon is the relative objective tolerance.
    optimizer <- optim(numeric(n), function(beta) evaluate(beta)$cost,
       gr = function(beta) evaluate(beta)$gradient, method = "L-BFGS-B",
       control = list(factr = 1e-15 / .Machine$double.eps, pgtol = 1e-7, maxit = 500, lmm = 10))
    if (optimizer$convergence != 0) stop(optimizer$message)
    relative <- max(abs(evaluate(optimizer$par)$gradient)) / mean(row)
    stopifnot(relative < 1e-4)
    result <- numeric(length(value))
    result[ok] <- expected(optimizer$par)$value
    list(counts = result, coefficient = optimizer$par, gradient = relative,
         evaluations = unname(optimizer$counts[1L]))
}
