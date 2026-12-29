# 21_variant/arm_balance.R
# Balance functions for 21e and the separate three-role analysis in 21g.
# All matrices have one row per retained locus, left arm then right arm.

balance_marks <- c("atac","ac","ub","z","zub","zac","me3","k36me2","k36me3","ring")
other_half <- c(A = "B", B = "A")

# Recover the two control values from stored arm mean and right-minus-left.
baseline_arms <- function(data, key) {
  difference <- data[[key]]
  average <- data[[paste0(key,"mean")]]
  if (is.null(difference) || is.null(average)) stop("Missing control fields for ",key)
  cbind(L = average - difference/2, R = average + difference/2)
}

# One row per selected element. Each feature changes sign when arms are
# exchanged. Compute nonlinear functions first, then subtract left from right.
balance_features <- function(data, chromatin_split, dna_split, extra = character()) {
  arms <- list(gc = cbind(data$gc_L,data$gc_R),
               nref = cbind(data$nref_L,data$nref_R),
               ncg = cbind(data$ncg_L,data$ncg_R))
  arms$frac <- arms$ncg / arms$nref
  arms$nref <- log2(arms$nref)
  arms$ncg <- log2(arms$ncg)
  for (mark in c("sum","hmc","ac","ub","me3"))
    arms[[paste0("P12_",mark)]] <- baseline_arms(data,paste0("e_",mark,"_ctrl"))
  for (mark in balance_marks)
    arms[[mark]] <- baseline_arms(data,paste0(mark,"_",chromatin_split,"ctrl"))
  if (!is.null(dna_split)) {
    for (mark in c("sum","hmc"))
      arms[[mark]] <- baseline_arms(data,paste0(mark,"_",dna_split,"ctrl"))
  }

  moments <- list()
  signed_difference <- function(a) a[,2] - a[,1]
  thresholds <- c(.1,.25,.5,.75,.9)
  quantile_features <- c("sum","hmc","P12_sum","P12_hmc","ac","atac","z","ub","me3","nref","gc")
  for (name in names(arms)) {
    x <- arms[[name]]
    stopifnot(nrow(x) == nrow(data), ncol(x) == 2L, all(is.finite(x)))
    scale <- sqrt(mean((x-mean(x))^2))
    if (scale < 1e-8) next
    z <- (x - mean(x)) / scale
    moments[[name]] <- signed_difference(x)
    moments[[paste0(name,"^2")]] <- signed_difference(z^2)
    if (name %in% quantile_features) {
      breaks <- quantile(x, thresholds, type = 7L, names = FALSE)
      for (i in seq_along(thresholds))
        moments[[paste0(name,"_q",thresholds[i])]] <- signed_difference(x > breaks[i])
    }
  }

  interactions <- c("sum*hmc","gc*nref","sum*gc","P12_sum*P12_hmc","ac*atac","z*ac","ub*ac",
                    "ub*atac","ac*sum","atac*sum","ub*sum","z*sum","ub*k36me2","ub*me3")
  for (name in interactions) {
    parts <- strsplit(name,"*",fixed=TRUE)[[1L]]
    if (!all(parts %in% names(arms))) next
    x <- arms[[parts[1]]]
    y <- arms[[parts[2]]]
    moments[[name]] <- signed_difference((x - mean(x)) * (y - mean(y)))
  }
  # Optional sensitivity. Measured change in the other assay might be on
  # the biological path of interest, so do not absorb it into the main fit.
  for (mark in extra) {
    moments[[paste0("delta_",mark)]] <- data[[mark]]
    moments[[paste0("delta2_",mark)]] <- data[[mark]] * data[[paste0(mark,"_broad")]]
  }
  use <- vapply(moments, sd, numeric(1)) > 1e-7
  do.call(cbind, moments[use])
}

# Fit a binomial model with a small squared-coefficient penalty. Scaling
# is by the population SD without recentering. The intercept, which is
# unpenalized, is needed to balance the marginal choice of right versus left.
# Alpha multiplies the penalty on the summed likelihood. The score and
# Newton decrement are assessed on the per-locus scale.
orientation_fit <- function(signal, is_right, alpha = .005, tol = 1e-9, maxit = 100L) {
  x <- cbind(signal, intercept = 1)
  y <- as.numeric(is_right)
  n <- nrow(x)
  penalty <- c(rep(alpha, ncol(signal)),0)
  beta <- numeric(ncol(x))
  eta <- numeric(n)
  objective <- function(b, linear) {
    loss <- pmax(linear,0) - y * linear + log1p(exp(-abs(linear)))
    (sum(loss) + .5 * sum(penalty * b^2)) / n
  }
  gradient <- function(b, linear) {
    # Evaluate the residual without subtracting two near-one numbers.
    residual <- ifelse(is_right,-plogis(-linear),plogis(linear))
    as.vector(crossprod(x,residual)) + penalty * b
  }
  value <- objective(beta,eta)
  score <- gradient(beta,eta)
  for (iteration in seq_len(maxit)) {
    variance <- plogis(eta) * plogis(-eta)
    # The historical solver abandoned a Newton step when more than
    # one quarter of pointwise curvatures were nonpositive. Retain
    # this numerical diagnostic for the unpenalized separation run.
    if (alpha == 0 && mean(variance <= 0) > .25) break
    hessian <- crossprod(x * sqrt(variance))
    diag(hessian) <- diag(hessian) + penalty
    # A completely separating, unpenalized fit can become singular in
    # the support diagnostic. Preserve its unresolved status if so.
    if (alpha == 0 && rcond(hessian) < .Machine$double.eps) break
    root <- chol(hessian)
    step <- -backsolve(root,forwardsolve(t(root),score))
    decrement <- -sum(score * step) / n
    update <- as.vector(x %*% step)
    for (factor in 2^-(0:20)) {
      next_beta <- beta + factor * step
      next_eta <- eta + factor * update
      new_value <- objective(next_beta,next_eta)
      new_score <- gradient(next_beta,next_eta)
      sufficient <- new_value - value <= -factor * decrement / 2048
      precise <- max(abs(new_score)) / n <= tol ||
                 (abs(new_value - value) <= abs(value) * 16 * .Machine$double.eps &&
                  sum(new_score * step) <= (1 - 2/2048) * decrement * n)
      if (sufficient || precise) break
    }
    if (!(sufficient || precise)) break
    beta <- next_beta
    value <- new_value
    eta <- next_eta
    score <- new_score
    if (max(abs(score)) / n <= tol && .5 * decrement <= tol)
      return(list(probability = plogis(as.vector(x %*% beta)), coefficients = beta,
                  iterations = iteration, converged = TRUE, fallback = FALSE))
  }

  # An emergency quasi-Newton step is restricted to the diagnostic.
  # Do not manufacture a supported estimate from an unidentifiable fit.
  if (alpha != 0) stop("Penalized logistic fit did not converge")
  result <- optim(beta, function(b) objective(b,as.vector(x %*% b)),
                  function(b) gradient(b,as.vector(x %*% b))/n,
                  method = "L-BFGS-B", control = list(maxit = maxit - iteration,
                                                      factr = 64, pgtol = tol, lmm = 10))
  list(probability = plogis(as.vector(x %*% result$par)), coefficients = result$par,
       iterations = iteration, fallback_step = iteration,
       gradient_evaluations = as.integer(result$counts["gradient"]),
       converged = result$convergence == 0L, fallback = TRUE)
}

# Overlap weights are the fitted probability of the *other* choice.
# A site has little influence when its direction is nearly certain.
overlap_weights <- function(score, features, alpha = .005, tol = 1e-9) {
  orientation <- sign(score)
  stopifnot(all(abs(orientation) == 1))
  population_sd <- sqrt(colMeans(sweep(features, 2, colMeans(features))^2))
  signal <- sweep(features, 2, population_sd, "/")
  fit <- orientation_fit(signal,score > 0,alpha,tol)
  w <- ifelse(score > 0, 1 - fit$probability, fit$probability)
  w <- w / sum(w)
  stopifnot(all(is.finite(w)), min(w) >= 0, abs(sum(w) - 1) < 1e-12)
  before <- as.vector(crossprod(orientation,signal)) / length(w)
  after <- as.vector(crossprod(orientation * w,signal))
  balance <- data.table(feature = colnames(signal), unweighted = before, weighted = after)
  ess <- 1 / sum(w^2)
  intercept <- sum(w * orientation)
  imbalance <- max(abs(after))
  supported <- fit$converged && ess >= 500 && ess >= .02 * length(w) &&
               imbalance < .005 && abs(intercept) < .0001
  list(w = w, fit = fit, balance = balance, ess = ess, intercept = intercept,
       imbalance = imbalance, supported = supported)
}

# Report the DNA signal in the independent batch (or both in the baseline
# comparison), every contributing biological pool and the genomic interval.
weighted_dna <- function(data, selector, estimate, test, draws) {
  w <- estimate$w
  sign <- sign(selector)
  signed_weight <- sign * w
  columns <- if (test == "both") dna_ends else paste0(dna_ends,"_",test)
  y <- as.matrix(data[, ..columns])
  oriented <- y * sign
  observed <- as.vector(crossprod(w,oriented))
  stopifnot(abs(observed[1] + observed[2] - observed[3]) < 1e-5)
  intervals <- chromosome_intervals(oriented,data$chrom,draws,w)
  response <- vapply(balance_marks,function(k) sum(signed_weight * data[[k]]),numeric(1))
  info <- c(list(N = nrow(data), ESS = estimate$ess, max_weight = max(w),
                 frac_right = sum(w[sign > 0]), score = sum(w * abs(selector))),as.list(response))
  contributing <- switch(test, both = 1:4, A = c(1L,3L), B = c(2L,4L))
  rows <- lapply(seq_along(dna_ends),function(j) {
    mark <- dna_ends[j]
    samples <- as.matrix(data[, paste0(mark,"_y",0:7),with=FALSE])
    library_effect <- as.vector(crossprod(signed_weight,samples))
    stratum <- library_effect[contributing+4] - library_effect[contributing]
    stopifnot(abs(mean(stratum) - observed[j]) < 2e-6)
    values <- list(outcome = mark, effect = observed[j], chr025 = intervals[1,j], chr975 = intervals[2,j],
                   positive = sum(w[oriented[,j] > 1e-5]), negative = sum(w[oriented[,j] < -1e-5]),
                   control = mean(library_effect[contributing]), min_pair = min(stratum), max_pair = max(stratum),
                   early = sum(signed_weight * data[[paste0("e_",mark)]]))
    for (i in contributing) {
      values[[paste0("ctrl",i-1L)]] <- library_effect[i]
      values[[paste0("mut",i-1L)]] <- library_effect[i+4L]
    }
    as.data.table(c(info,values))
  })
  rbindlist(rows)
}
