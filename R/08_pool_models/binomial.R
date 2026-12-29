# 08_pool_models/binomial.R
# A grouped binomial model for each interval. The eight columns contain
# independent library totals, not repeated rows for individual reads.

# The information matrix for one gene is t(X) %*% diag(weight) %*% X.
# Use the same calculation for all currently active regions in parallel.
# Each cell of L holds one vector indexed by region, with I = L %*% t(L).
# Two forward solves give the score update and column 2 of inverse(L).
# Its squared norm is the variance of the genotype coefficient.
binomial_step <- function(design, weight, score) {
  p <- ncol(design)
  n <- nrow(score)
  L <- array(0, c(n, p, p))
  rhs <- inverse_column <- matrix(0, n, p)
  for (i in seq_len(p)) {
    for (j in seq_len(i)) {
      value <- drop(weight %*% (design[, i] * design[, j]))
      for (k in seq_len(j - 1L)) value <- value - L[, i, k] * L[, j, k]
      L[, i, j] <- if (i == j) sqrt(value) else value / L[, j, j]
    }
    rhs[, i] <- score[, i]
    inverse_column[, i] <- as.integer(i == 2L)
    for (k in seq_len(i - 1L)) {
      rhs[, i] <- rhs[, i] - L[, i, k] * rhs[, k]
      inverse_column[, i] <- inverse_column[, i] - L[, i, k] * inverse_column[, k]
    }
    rhs[, i] <- rhs[, i] / L[, i, i]
    inverse_column[, i] <- inverse_column[, i] / L[, i, i]
  }
  change <- matrix(0, n, p)
  for (i in rev(seq_len(p))) {
    value <- rhs[, i]
    if (i < p) for (k in (i + 1L):p) value <- value - L[, k, i] * change[, k]
    change[, i] <- value / L[, i, i]
  }
  list(change = change, variance = rowSums(inverse_column^2))
}

# Newton updates stop at an absolute change below 1e-9 in all coefficients.
# Keep the original logit guard at 25. Empty or separated regions remain
# in the adjustment family with p = 1 and no coefficient.
fit_binomial <- function(success, depth, design) {
  stopifnot(all(success >= 0 & success <= depth), all(depth > 0),
            ncol(depth) == nrow(design), qr(design)$rank == ncol(design))
  residual_df <- nrow(design) - ncol(design)
  count <- rowSums(success)
  other <- rowSums(depth - success)
  coefficients <- matrix(0, nrow(depth), ncol(design))
  coefficients[, 1] <- log((count + .5) / (other + .5))
  active <- count > 0 & other > 0
  fitted <- rep(FALSE, nrow(depth))
  variance <- dispersion <- rep(NA_real_, nrow(depth))
  for (iteration in seq_len(80)) {
    i <- which(active)
    if (!length(i)) break
    b <- coefficients[i, , drop = FALSE]
    fitted_rate <- plogis(b %*% t(design))
    n <- depth[i, , drop = FALSE]
    residual <- success[i, , drop = FALSE] - n * fitted_rate
    weight <- n * (fitted_rate * (1 - fitted_rate))
    step <- binomial_step(design, weight, residual %*% design)
    updated <- b + step$change
    logits <- matrixStats::rowMaxs(abs(updated %*% t(design)))
    finite <- is.finite(logits) & logits < 25
    converged <- finite & matrixStats::rowMaxs(abs(step$change)) < 1e-9
    if (any(converged)) {
      done <- i[converged]
      fitted[done] <- TRUE
      variance[done] <- step$variance[converged]
      dispersion[done] <- rowSums((residual^2 / weight)[converged, , drop = FALSE]) / residual_df
    }
    active[i[converged | !finite]] <- FALSE
    coefficients[i, ] <- updated
  }
  if (any(active)) stop("No convergence at row ", which(active)[1])
  coefficients[!fitted, ] <- NA_real_
  result <- data.frame(ok = fitted, beta = coefficients[, 2], se = sqrt(variance), phi = dispersion)
  result$wald <- (result$beta / result$se)^2
  adjusted <- result$wald / pmax(1, result$phi)
  p_values <- list(fixed = pchisq(result$wald, 1, lower.tail = FALSE),
                   scaled = pchisq(adjusted, 1, lower.tail = FALSE),
                   scaled_t = pf(adjusted, 1, residual_df, lower.tail = FALSE))
  for (method in names(p_values)) {
    p <- p_values[[method]]
    p[!fitted] <- 1
    stopifnot(all(is.finite(p)))
    result[[paste0("p_", method)]] <- p
    result[[paste0("q_", method)]] <- p.adjust(p, method = "BH")
  }
  result
}
