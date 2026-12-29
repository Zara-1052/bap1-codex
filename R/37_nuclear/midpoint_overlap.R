# 37_nuclear/midpoint_overlap.R
# Balance P10 and P20 profiles across high versus low P14 activity.
# All choices here use external reference signal, never a Bap1 contrast.

# Polynomials, quantile indicators and all pairwise interactions precede
# centering. The expanded model adds Brd4, and for Frank also peak calls.
endpoint_terms <- function(d, spec) {
    columns <- c("ctrl4", "ctrl14")
    if (spec %in% c("development_Brd4", "ac_status")) columns <- c(columns, "P22_Brd4")
    scores <- developmental_scores(d, .05)
    terms <- list()
    for (name in columns) {
        x <- scores[[name]]
        for (power in 1:3) terms[[paste0(name, "^", power)]] <- x^power
        for (p in c(.1, .25, .5, .75, .9)) terms[[paste(name, "above", p)]] <- as.numeric(x > quantile(x, p))
    }
    if (spec == "ac_status") {
        for (level in sort(unique(d$ac_frank))) terms[[paste("frank", level)]] <- as.numeric(d$ac_frank == level)
    }
    for (pair in combn(columns, 2L, simplify = FALSE)) {
        u <- scores[[pair[1]]]
        v <- scores[[pair[2]]]
        name <- paste(pair, collapse = " times ")
        terms[[name]] <- u * v
        terms[[paste(name, "times left")]] <- u^2 * v
        terms[[paste(name, "times right")]] <- u * v^2
    }
    x <- do.call(cbind, terms)
    centered <- sweep(x, 2L, colMeans(x), "-")
    spread <- sqrt(colMeans(centered^2))
    active <- spread > 1e-8
    sweep(centered[, active, drop = FALSE], 2L, spread[active], "/")
}
# R Newton fit corresponding to the L2 logistic model. The intercept
# is unpenalized. The 0.01 coefficient multiplies the slope penalty
# on the summed log likelihood, before dividing by the sample count.
midpoint_probability <- function(terms, high, alpha = .01, tolerance = 1e-9) {
    x <- cbind(terms, intercept = 1)
    n <- nrow(x)
    y <- as.numeric(high)
    p <- ncol(x)
    coefficient <- numeric(p)
    penalty <- c(rep(alpha, p - 1L), 0)
    evaluate <- function(beta) {
        eta <- as.vector(x %*% beta)
        probability <- plogis(eta)
        loss <- sum(pmax(eta, 0) + log1p(exp(-abs(eta))) - y * eta) + sum(penalty * beta^2) / 2
        gradient <- as.vector(crossprod(x, probability - y)) + penalty * beta
        list(loss = loss / n, gradient = gradient / n, probability = probability)
    }
    fit <- evaluate(coefficient)
    for (iteration in 1:100) {
        hessian <- (crossprod(x, x * (fit$probability * (1 - fit$probability))) + diag(penalty)) / n
        step <- as.vector(solve(hessian, -fit$gradient))
        slope <- sum(fit$gradient * step)
        stopifnot(slope <= 0)
        # Halve only when the full Newton step fails sufficient decrease.
        # Allow for loss evaluations equal at machine precision.
        accepted <- FALSE
        for (scale in 2^-(0:20)) {
            trial <- evaluate(coefficient + scale * step)
            change <- trial$loss - fit$loss
            accepted <- change <= scale * slope / 2048 ||
                        (scale == 1 && abs(slope / 2048) <= tolerance && max(abs(trial$gradient)) <= tolerance) ||
                        (abs(change) <= 16 * .Machine$double.eps * abs(fit$loss) &&
                         sum(trial$gradient * step) <= (2 / 2048 - 1) * slope)
            if (accepted) break
        }
        if (!accepted) stop("No acceptable step at iteration ", iteration)
        coefficient <- coefficient + scale * step
        fit <- trial
        decrement <- as.numeric(crossprod(step, hessian %*% step)) / 2
        if (max(abs(fit$gradient)) <= tolerance && decrement <= tolerance) break
    }
    stopifnot(iteration < 100L)
    list(probability = fit$probability, iteration = iteration, gradient = max(abs(fit$gradient)),
         decrement = decrement, coefficients = setNames(coefficient, colnames(x)))
}

# One timing tail at a time. The quantity being balanced is endpoint
# signal, while the comparison is upper versus lower P14 intensity.
match_p14 <- function(d, high, low, spec) {
    stopifnot(!any(high & low), any(high), any(low))
    used <- which(high | low)
    weight <- numeric(nrow(d))
    if (spec == "unweighted") {
        weight[used] <- 1
        imbalance <- NA_real_
        fit <- NULL
    } else {
        design <- endpoint_terms(d[used], spec)
        selected <- high[used]
        fit <- midpoint_probability(design, selected)
        weight[used] <- ifelse(selected, 1 - fit$probability, fit$probability)
        a <- weight[used] * selected
        b <- weight[used] * !selected
        imbalance <- max(abs(crossprod(a / sum(a) - b / sum(b), design)))
    }
    stopifnot(all(is.finite(weight) & weight >= 0))
    divide <- function(which) {
        w <- weight * which
        list(w = w / sum(w), n = sum(which), imbalance = imbalance)
    }
    list(strong = divide(high), weak = divide(low), fit = fit)
}

# An alternative chooses timing first, then re-ranks P14 within crossed
# endpoint deciles. Exclude cells with fewer than twenty sites.
midpoint_design <- function(d, label, level) {
    if (label == "matched_mid") {
        selected <- if (level == "quantile") (d$d4 + d$d14) / 2 >= .15 else rep(TRUE, nrow(d))
        cuts <- quantile(d$timing[selected], c(.2, .8))
    }
    arms <- fits <- list()
    for (sign in c(1L, -1L)) {
        if (label == "matched_mid") {
            include <- which(selected & (if (sign == 1L) d$timing >= cuts[2] else d$timing <= cuts[1]))
            bins <- d[include, .(a = quantile_bins(d4, 10L), b = quantile_bins(d14, 10L), middle = d8)]
            bins[, c("size", "portion") := .(.N, rank(middle, ties.method = "average") / .N), by = .(a, b)]
            strong <- weak <- rep(FALSE, nrow(d))
            strong[include] <- bins$size >= 20L & bins$portion > .7
            weak[include] <- bins$size >= 20L & bins$portion <= .3
            assignments <- match_p14(d, strong, weak, "development")
        } else {
            cutoff <- if (level == "tails") 3L else 5L
            chosen <- d$time_group %in% sign
            strong <- chosen & d$mid_bin >= 10 - cutoff
            weak <- chosen & d$mid_bin < cutoff
            assignments <- match_p14(d, strong, weak, label)
        }
        for (class in c("strong", "weak")) {
            arms[[paste(class, sign)]] <- c(assignments[[class]], list(activity = class, direction = sign))
        }
        fits[[as.character(sign)]] <- assignments$fit
    }
    list(arms = arms, fits = fits)
}
