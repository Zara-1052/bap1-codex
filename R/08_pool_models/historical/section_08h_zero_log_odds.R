# 08_pool_models/historical/section_08h_zero_log_odds.R
# Can a numerical sign on a near-zero fitted coefficient be reproduced?
# Unit: P12 peak, first with the one-count addition and then without.
# Inputs: 07c P12 peak counts, 08a design, 08c native R estimates.
# Outputs: 08_pool_models/historical/solver_signs.tsv.gz and solver_differences.tsv
# Working directory: research/R
# Rscript 08_pool_models/historical/section_08h_zero_log_odds.R

source("shared/formats.R")
source("shared/precision.R")
out <- "08_pool_models/historical"
x <- readRDS("08_pool_models/tables/designs.rds")$P12$genotype[, c("(Intercept)", "gt", "male")]
counts <- data.table::fread("07_regional_counts/historical/P12_peaks_counts.tsv.gz",
                            data.table = FALSE, check.names = FALSE)
np <- reticulate::import("numpy", convert = FALSE)
expit <- reticulate::import("scipy.special", convert = FALSE)$expit

# 1. In the historical code the direction diagnostic distinguished positive
# and negative at exactly zero. Replay its low-level matrix operations in
# the original libraries. All design, update and stop rules are shown here.
as_c <- function(x) np$ascontiguousarray(x, dtype = "float64")
multiply <- function(a, b) reticulate::py_to_r(np$matmul(as_c(a), as_c(b)))
historical_log_odds <- function(y, n, design) {
  success <- rowSums(y)
  failure <- rowSums(n - y)
  beta <- matrix(0, nrow(y), ncol(design))
  beta[,1] <- reticulate::py_to_r(np$log(as_c((success + .5) / (failure + .5))))
  active <- success > 0 & failure > 0
  estimated <- rep(FALSE, nrow(y))
  for (iteration in seq_len(80)) {
    rows <- which(active)
    if (!length(rows)) break
    b <- beta[rows, , drop = FALSE]
    # Inverse logit is 1/(1+exp(-eta)). Use expit to preserve the
    # original rounding in this specific historical calculation.
    eta <- multiply(b, t(design))
    rate <- reticulate::py_to_r(expit(as_c(eta)))
    w <- rate * (1 - rate) * n[rows, , drop = FALSE]
    residual <- y[rows, , drop = FALSE] - n[rows, , drop = FALSE] * rate
    score <- multiply(residual, design)
    # I = X' diag(w) X. Use an independent solve for each active row.
    weighted_x <- array(0, c(length(rows), nrow(design), ncol(design)))
    for (k in seq_len(ncol(design))) weighted_x[, , k] <- sweep(w, 2, design[, k], "*")
    information <- np$matmul(as_c(t(design)), as_c(weighted_x))
    right <- array(score, c(length(rows), ncol(design), 1L))
    update <- reticulate::py_to_r(np$linalg$solve(information, as_c(right)))
    dim(update) <- dim(b)
    beta[rows, ] <- b + update
    bounded <- matrixStats::rowMaxs(abs(multiply(b + update, t(design)))) < 25
    converged <- bounded & matrixStats::rowMaxs(abs(update)) < 1e-9
    estimated[rows[converged]] <- TRUE
    active[rows[converged | !bounded]] <- FALSE
  }
  if (any(active)) stop("No convergence at ", which(active)[1])
  ifelse(estimated, beta[, 2], NA_real_)
}

# 2. Use identical counts, addition and design with both linear algebra
# implementations. Keep raw signs and record how many calls they affect.
results <- list()
for (addition in c(1L, 0L)) {
  file <- if (addition) "P12_peaks_published_wald.tsv.gz" else "P12_peaks_wald.tsv.gz"
  fits <- data.table::fread(file.path(out, file), na.strings = "NA", data.table = FALSE)
  for (mark in c("mc", "hmc")) {
    selection <- fits[fits$mark == mark, ]
    stopifnot(identical(counts$source_idx, selection$source_idx))
    y <- as.matrix(counts[paste0(rownames(x), "_", mark)]) + addition
    n <- as.matrix(counts[paste0(rownames(x), "_total_c")]) + 2 * addition
    beta <- historical_log_odds(y, n, x)
    results[[paste(mark, addition)]] <- data.frame(addition, mark, source_idx = counts$source_idx,
      chrom = counts$chrom, start = counts$start, end = counts$end, beta_historical = beta,
      beta_R = selection$beta, q_fixed = selection$q_fixed,
      sign_diff = sign(beta) != sign(selection$beta))
  }
}
pairs <- do.call(rbind, results)
changed <- pairs[which(pairs$sign_diff), ]
print(changed)
write_precise(pairs, file.path(out, "solver_signs.tsv.gz"))
write_precise(changed, file.path(out, "solver_differences.tsv"))
cat("Saved all comparisons in", out, "\n")
