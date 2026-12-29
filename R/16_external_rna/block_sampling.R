# 16_external_rna/block_sampling.R
# Measure uncertainty across genomic neighborhoods. These intervals are
# conditional on the sampled animals. See 16m for the first worked example.
source("shared/formats.R")

# Only the random integer generator uses NumPy, to regenerate the PCG64
# stream. R decides the ordering, draws per replicate and the statistic.
# Each row of the draw record identifies one complete set of resamples.
# Digests use zero-based little-endian indices and tab-separated gid/block
# lines in analysis order so they can be checked independently.
block_draws <- function(gid,block,stream,sorted = FALSE,n = 1000L) {
  stopifnot(length(gid) == length(block),!anyNA(block),!anyDuplicated(gid))
  groups <- unique(block)
  if (sorted) groups <- sort(groups,method = "radix")
  index <- match(block,groups)
  size <- length(groups)
  integers <- as.integer(reticulate::py_to_r(stream$integers(0L,size,size = as.integer(n*size))))
  drawn <- matrix(integers+1L,nrow = size,ncol = n)
  weights <- vapply(seq_len(n),function(i) tabulate(drawn[,i],nbins = size),integer(size))
  stopifnot(all(colSums(weights) == size))
  pairs <- paste(gid,block,sep = "\t",collapse = "\n")
  record <- data.frame(n_genes = length(gid),n_blocks = size,replicates = n,
     genes_sha256 = digest::digest(charToRaw(pairs),algo = "sha256",serialize = FALSE),
     blocks_sha256 = digest::digest(charToRaw(paste(groups,collapse = "\n")),algo = "sha256",serialize = FALSE),
     draws_sha256 = digest::digest(writeBin(integers,raw(),size = 2L,endian = "little"),
                                    algo = "sha256",serialize = FALSE))
  list(index = index,groups = groups,weights = weights,record = record)
}
pcg64 <- function(seed) {
  np <- reticulate::import("numpy",convert = FALSE)
  np$random$default_rng(as.integer(seed))
}

# Sum within blocks once. Drawing a block k times then contributes each
# of its genes k times. This is equivalent to concatenating resampled rows.
resampled_sums <- function(columns,draws) {
  totals <- rowsum(columns,draws$index)
  crossprod(draws$weights,totals)
}
correlation_draws <- function(x,y,draws) {
  moments <- resampled_sums(cbind(n = 1,x,y,xx = x*x,yy = y*y,xy = x*y),draws)
  covariance <- moments[,"xy"]-moments[,"x"]*moments[,"y"]/moments[,"n"]
  variance_x <- moments[,"xx"]-moments[,"x"]^2/moments[,"n"]
  variance_y <- moments[,"yy"]-moments[,"y"]^2/moments[,"n"]
  data.frame(r = covariance/sqrt(variance_x*variance_y),slope = covariance/variance_x)
}
interval95 <- function(x) unname(quantile(x,c(.025,.975),type = 7))

# Use each genomic draw for both correlations so the difference is paired
# at the gene level. Preserve order of first block appearance in this test.
correlation_difference <- function(data,x,y,z,stream) {
  draws <- block_draws(data$gid,data$block,stream)
  a <- correlation_draws(x,y,draws)$r
  b <- correlation_draws(x,z,draws)$r
  list(interval = interval95(a-b),record = draws$record)
}
