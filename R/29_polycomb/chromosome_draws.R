# 29_polycomb/chromosome_draws.R
source("shared/formats.R")
# Resample whole observed chromosomes. Keep one copy-count vector
# per draw so all signals, groups and denominators use the same sample.
# Five held-out chromosomes allow all 5^5 ordered draws. For larger
# sets the historical multinomial stream supplied 3,000 draws.
chromosome_draws <- function(chrom,seed=878839L,draws=3000L) {
  labels <- sort(unique(chrom),method="radix")
  k <- length(labels)
  if (k<5L) stop("Fewer than five observed chromosomes")
  if (k==5L) {
    grid <- expand.grid(rep(list(seq_len(k)),k))
    all <- as.matrix(grid[,k:1])
    multiplicities <- vapply(seq_len(k),function(j)rowSums(all==j),numeric(nrow(all)))
  } else {
    rng <- reticulate::import("numpy",convert=FALSE)$random$default_rng(as.integer(seed))
    multiplicities <- reticulate::py_to_r(rng$multinomial(as.integer(k),rep(1/k,k),size=as.integer(draws)))
  }
  stopifnot(all(rowSums(multiplicities)==k))
  colnames(multiplicities) <- labels
  multiplicities
}
chromosome_totals <- function(values,chrom,draws) {
  if (is.null(dim(values))) values <- matrix(values,ncol=1L)
  summed <- rowsum(values,chrom,reorder=FALSE)
  if (!setequal(rownames(summed),colnames(draws))) stop("Draw and signal chromosomes disagree")
  draws%*%summed[colnames(draws),,drop=FALSE]
}
