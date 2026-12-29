# 08_pool_models/chromosome_risks.R
# Compute peak event risks by resampling the 19 autosomes. Keep every
# event on one chromosome together. Draws describe genomic sensitivity
# at fixed biological samples and fixed multiple-testing decisions.
source("shared/formats.R")
draw_autosomes <- function(chromosomes, repetitions = 8000L, seed = 88203L) {
  # The source used lexicographic names from get_dummies. A different
  # chromosome order with the same seed gives different intervals.
  order <- sort(unique(chromosomes), method = "radix")
  n <- length(order)
  stopifnot(setequal(order, paste0("chr", 1:19)))
  np <- reticulate::import("numpy", convert = FALSE)
  generator <- np$random$default_rng(as.integer(seed))
  draws <- reticulate::py_to_r(generator$multinomial(n, rep(1 / n, n), size = as.integer(repetitions)))
  colnames(draws) <- order
  stopifnot(all(rowSums(draws) == n))
  draws
}
peak_risks <- function(d, target, call, draws) {
  yes <- d$Annotation == target
  ref <- d$Annotation == "K119ub_Invariant"
  stopifnot(!any(yes & ref), !anyNA(call), nrow(d) == length(call))
  # First two columns are events and total in the target group.
  # The other two give the same counts in the comparison group.
  flags <- cbind(yes & call, yes, ref & call, ref) * 1
  totals <- rowsum(flags, d$chrom)[colnames(draws), , drop = FALSE]
  weights <- rbind(rep(1, ncol(draws)), draws)
  values <- weights %*% totals
  n <- values[,2]
  m <- values[,4]
  events <- values[,1]
  other <- values[,3]
  rate <- events / n
  reference <- other / m
  difference <- rate - reference
  ci <- function(v) unname(quantile(v[-1], c(.025,.975), type = 7))
  interval <- ci(difference)
  out <- data.frame(n = n[1], events = events[1], ref_n = m[1], ref_events = other[1],
    risk = rate[1], ref_risk = reference[1], difference = difference[1], lo = interval[1], hi = interval[2],
    odds_ratio = NA_real_, risk_ratio = NA_real_, draws_all_cells = NA_real_,
    odds_lo = NA_real_, odds_hi = NA_real_, ratio_lo = NA_real_, ratio_hi = NA_real_)
  # Preserve the original decision to withhold a ratio interval if even
  # one resample has a zero cell. The absolute difference remains defined.
  valid <- events > 0 & events < n & other > 0 & other < m
  if (valid[1]) {
    odds <- (events / (n - events)) / (other / (m - other))
    ratio <- rate / reference
    out$odds_ratio <- odds[1]
    out$risk_ratio <- ratio[1]
    out$draws_all_cells <- mean(valid[-1])
    if (all(valid)) {
      out$odds_lo <- ci(odds)[1]
      out$odds_hi <- ci(odds)[2]
      out$ratio_lo <- ci(ratio)[1]
      out$ratio_hi <- ci(ratio)[2]
    }
  }
  out
}
