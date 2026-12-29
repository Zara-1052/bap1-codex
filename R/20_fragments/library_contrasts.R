# 20_fragments/library_contrasts.R
# Group-balanced contrasts from investigations/development/code/external_contrasts.py.
# Rows of each input are biological samples. Columns can be individual endpoints
# or many related outcomes measured in exactly the same samples.

# Enumerate every balanced label allocation within each collection. A column
# is a possible genotype assignment and each row is one observed library.
balanced_assignments <- function(strata, mutant) {
  groups <- split(seq_along(strata), strata, drop = TRUE)
  choices <- lapply(groups, function(i) {
    n <- sum(mutant[i])
    if (2L * n != length(i)) stop("Unbalanced stratum at library ", i[1L])
    combn(i, n)
  })
  combinations <- expand.grid(lapply(choices, function(z) seq_len(ncol(z))))
  assignment <- matrix(FALSE, nrow = length(mutant), ncol = nrow(combinations))
  for (j in seq_along(choices)) {
    ids <- choices[[j]][, combinations[[j]], drop = FALSE]
    assignment[cbind(as.vector(ids), rep(seq_len(ncol(ids)), each = nrow(ids)))] <- TRUE
  }
  assignment
}

# Two-sided t intervals for an observed difference and its estimated sampling error.
effect_interval <- function(delta, se, df) {
  half <- qt(.975, df) * se
  data.table::data.table(delta = delta, se = se, df = as.numeric(df), lo = delta - half, hi = delta + half,
                         p = 2 * pt(-abs(delta / se), df))
}

# Mutant minus control. For >1 balanced stratum, include a separate intercept
# per stratum and fit a common mutant effect. With one stratum use Welch's
# unequal-variance test. Return one row per column of the input matrix.
contrast_libraries <- function(values, mutant, strata = NULL) {
  values <- as.matrix(values)
  mutant <- as.logical(mutant)
  if (is.null(strata)) strata <- rep(1L, length(mutant))
  stopifnot(nrow(values) == length(mutant), length(strata) == length(mutant),
            !anyNA(strata), !anyNA(mutant), all(is.finite(values)), all(0:1 %in% as.integer(mutant)))
  controls <- values[!mutant, , drop = FALSE]
  mutants <- values[mutant, , drop = FALSE]
  n <- nrow(controls)
  stopifnot(nrow(mutants) == n)
  wt <- colMeans(controls)
  mut <- colMeans(mutants)
  shift <- mut - wt

  if (length(unique(strata)) > 1L) {
    design <- cbind(mutant = as.integer(mutant), model.matrix(~ 0 + factor(strata)))
    fit <- lm.fit(design, values)
    stopifnot(fit$rank == ncol(design), max(abs(as.matrix(fit$coefficients)[1L, ] - shift)) < 1e-9)
    df <- nrow(values) - fit$rank
    variance <- colSums(as.matrix(fit$residuals)^2) / df
    se <- sqrt(variance * solve(crossprod(design))[1L, 1L])
  } else {
    va <- colSums(sweep(controls, 2, wt)^2) / (n * (n - 1))
    vb <- colSums(sweep(mutants, 2, mut)^2) / (n * (n - 1))
    df <- (va + vb)^2 / ((va^2 + vb^2) / (n - 1))
    se <- sqrt(va + vb)
  }
  estimates <- effect_interval(shift, se, df)
  assignments <- balanced_assignments(strata, mutant)
  # The observed assignment belongs to the null distribution. Count ties
  # within the original 1e-10 tolerance and include both tails.
  contrasts <- crossprod((2 * assignments - 1) / n, values)
  fraction <- colMeans(sweep(abs(contrasts), 2L, abs(shift) - 1e-10, ">="))
  estimates[, c("n_ctrl", "n_mut", "wt", "mut", "min_pair", "max_pair", "n_perm", "p_perm") :=
              list(n, n, wt, mut, apply(mutants, 2L, min) - apply(controls, 2L, max),
                   apply(mutants, 2L, max) - apply(controls, 2L, min), ncol(assignments), fraction)]
  estimates[]
}

# Different mice at each age. Sum independent sampling variances and use
# Welch-Satterthwaite degrees of freedom for adult minus earlier effects.
compare_ages <- function(early, adult) {
  a <- early$se^2
  b <- adult$se^2
  df <- (a + b)^2 / (a^2 / early$df + b^2 / adult$df)
  effect_interval(adult$delta - early$delta, sqrt(a + b), df)
}
