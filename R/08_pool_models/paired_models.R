# 08_pool_models/paired_models.R
# Each row is a gene or peak. Each column is one pool. Tests are
# two-sided and coefficient signs refer to the last design column.

# Build sex-adjusted and, optionally, batch-adjusted designs. The diagnostic
# assignments span all binary vectors orthogonal to the real design. Fixing
# pool 1 to zero removes sign-reversed duplicates.
pool_designs <- function(meta, adjust_batch = FALSE, diagnostics = FALSE) {
  meta$gt <- as.numeric(meta$condition == "mutant")
  meta$male <- as.numeric(meta$sex == "male")
  stopifnot(nrow(meta) == 8, all(meta$gt == rep(0:1, each = 4)))
  x <- if (adjust_batch) model.matrix(~ male + factor(batch) + gt, meta) else
    model.matrix(~ male + gt, meta)
  rownames(x) <- meta$sample_id
  stopifnot(qr(x)$rank == ncol(x))
  designs <- list(genotype = x)
  if (diagnostics) {
    for (number in 0:127) {
      label <- c(0L, rev(as.integer(intToBits(number)[1:7])))
      if (any(crossprod(label - .5, x) != 0)) next
      # At P12 every genotype-sex stratum has two real replicates.
      if (all(meta$stage == "P12") && any(colSums(matrix(label, nrow = 2)) != 1L)) next
      key <- paste0("pseudo_", paste(label, collapse = ""))
      designs[[key]] <- cbind(x, diagnostic = label)
    }
  }
  designs
}

# Give each pool equal weight. eBayes moderates residual variances with
# a trend in log10 of site count. Retain unestimable tests in the BH family
# by assigning p = 1, with no coefficient or standard error.
pool_limma <- function(fraction, design, sites, angular = FALSE, screen_fraction = FALSE) {
  values <- if (angular) asin(sqrt(fraction)) else 100 * fraction
  screen <- if (screen_fraction) fraction else values
  variable <- rowSums(abs(screen - rowMeans(screen))) > 1e-12
  fit <- limma::lmFit(values[variable, , drop = FALSE], design)
  estimable <- is.finite(fit$sigma) & fit$sigma > 1e-10
  if (!all(estimable)) {
    variable[which(variable)[!estimable]] <- FALSE
    fit <- limma::lmFit(values[variable, , drop = FALSE], design)
  }
  fit <- limma::eBayes(fit, trend = log10(sites[variable]), robust = TRUE)
  j <- ncol(design)
  out <- data.frame(beta = rep(NA_real_, nrow(values)), se = NA_real_, df = NA_real_, p = 1)
  out$beta[variable] <- fit$coefficients[, j]
  out$se[variable] <- fit$stdev.unscaled[, j] * sqrt(fit$s2.post)
  out$df[variable] <- fit$df.total
  out$p[variable] <- fit$p.value[, j]
  out$q <- p.adjust(out$p, "BH")
  if (!angular) {
    unadjusted <- rowMeans(fraction[, design[, j] == 1, drop = FALSE]) -
                  rowMeans(fraction[, design[, j] == 0, drop = FALSE])
    stopifnot(max(abs(out$beta[variable] - 100 * unadjusted[variable])) < 1e-6)
  }
  out
}

# For each library put the count of interest immediately before the
# remaining cytosine count. A separate intercept absorbs each pool's total.
# Matched offsets cancel. The last coefficient acts on successes only.
paired_edge <- function(success, depth, design) {
  other <- depth - success
  stopifnot(all(other >= 0), all(success >= 0), all(depth > 0))
  estimable <- rowSums(success) > 0 & rowSums(other) > 0
  observed <- matrix(0, nrow = sum(estimable), ncol = 2 * ncol(depth))
  observed[, c(TRUE, FALSE)] <- success[estimable, , drop = FALSE]
  observed[, c(FALSE, TRUE)] <- other[estimable, , drop = FALSE]
  paired <- edgeR::modelMatrixMeth(design)
  j <- ncol(paired)
  stopifnot(qr(paired)$rank == ncol(paired), all(paired[c(TRUE, FALSE), j] == design[, ncol(design)]),
            all(paired[c(FALSE, TRUE), j] == 0))
  fit <- edgeR::glmQLFit(observed, design = paired, lib.size = rep(1e6, ncol(observed)),
                        robust = TRUE, legacy = FALSE)
  test <- edgeR::glmQLFTest(fit, coef = j)
  out <- data.frame(beta = rep(NA_real_, nrow(depth)), se = NA_real_, df = NA_real_, p = 1)
  out$beta[estimable] <- test$table$logFC
  out$df[estimable] <- test$df.total
  out$p[estimable] <- test$table$PValue
  out$q <- p.adjust(out$p, "BH")
  cat("edgeR dispersion", fit$dispersion[1], "estimable", sum(estimable), "of", nrow(depth), "\n")
  out
}
