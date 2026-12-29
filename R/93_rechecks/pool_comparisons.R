# 93_rechecks/pool_comparisons.R
# Shared pool pairing and genomic uncertainty for the independent checks.
# P12 pools share one batch. Their final sample suffix defines the two folds.
pool_pairs <- function(libraries) {
  libraries$fold <- libraries$batch
  young <- libraries$stage == "P12"
  libraries$fold[young] <- as.integer(sub("^.*-", "", libraries$sample_id[young]))
  pairs <- merge(subset(libraries, condition == "control"), subset(libraries, condition == "mutant"),
                 by = c("stage", "sex", "fold"), suffixes = c("_control", "_mutant"))
  stopifnot(nrow(pairs) == 8L, !anyDuplicated(pairs[c("stage", "sex", "fold")]),
            setequal(c(pairs$offset_control, pairs$offset_mutant), 0:15))
  pairs <- pairs[order(pairs$stage != "adult", pairs$fold, pairs$sex), ]
  pairs$pair <- paste0(ifelse(pairs$stage == "adult", "b", "s"), pairs$fold, "_",
                       pairs$offset_control, "_", pairs$offset_mutant)
  pairs
}

# The estimate holds the measured libraries fixed. In each of the nineteen
# omitted-chromosome fits the remaining observations are weighted anew.
genomic_interval <- function(full, omitted) {
  n <- length(omitted)
  stopifnot(n == 19L, all(is.finite(c(full, omitted))))
  se <- sqrt((n - 1) / n * sum((omitted - mean(omitted))^2))
  half <- qt(0.975, n - 1) * se
  data.frame(estimate = full, se = se, lo = full - half, hi = full + half)
}
