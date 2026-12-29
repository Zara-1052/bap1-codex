# shared/pools.R
# Genomic omission describes sensitivity to the represented chromosomes.
# Column order of 'minus' is arbitrary. Rows are one complete chromosome
# omission each. For a single statistic supply a vector of 19 omissions.
chromosome_halfwidth <- function(minus, level = .95) {
  minus <- as.matrix(minus)
  blocks <- nrow(minus)
  stopifnot(blocks > 1)
  qt((1 + level) / 2, blocks - 1) * (blocks - 1) / sqrt(blocks) * apply(minus, 2, sd)
}

# Control and mutant in matching sex and batch/suffix order. Apply to
# library percentages or to differences within each library. The first
# dimension of a matrix is a set of genomic summaries. Keep four strata
# per age. The P12 suffix does not imply animal pairing.
pool_contrasts <- function(y) {
  stopifnot(ncol(y) == 16L)
  out <- y[, c(5:8,13:16), drop = FALSE] - y[, c(1:4,9:12), drop = FALSE]
  colnames(out) <- c("P12_F1","P12_F2","P12_M1","P12_M2","F1","F2","M1","M2")
  out
}

# Supply a first row with the full result followed by chromosome omissions.
# Report two different intervals. The first uses variation among the four
# strata and Welch degrees of freedom for comparisons across age. The
# second keeps the libraries fixed and omits one autosome at a time.
age_intervals <- function(contrasts) {
  stopifnot(ncol(contrasts) == 8L)
  early <- rowMeans(contrasts[,1:4])
  adult <- rowMeans(contrasts[,5:8])
  v0 <- var(contrasts[1,1:4]) / 4
  v1 <- var(contrasts[1,5:8]) / 4
  estimate <- cbind(P12 = early, adult = adult, interaction = adult - early)
  df <- c(3, 3, 3 * (v0 + v1)^2 / (v0^2 + v1^2))
  pool <- qt(.975, df) * sqrt(c(v0, v1, v0 + v1))
  genomic <- chromosome_halfwidth(estimate[-1,,drop = FALSE])
  value <- unname(estimate[1, ])
  data.frame(term = colnames(estimate), value, pool_low = value - pool, pool_high = value + pool,
             genome_low = value - genomic, genome_high = value + genomic,
             as.data.frame(contrasts[rep(1L, 3L), , drop = FALSE]), row.names = NULL)
}
