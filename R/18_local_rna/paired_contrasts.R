# 18_local_rna/paired_contrasts.R
# Library-level comparisons for 18e onward.
# Each matrix has sites in rows and metadata-matched pairs in adjacent columns.
# Run with   Rscript 18_local_rna/section_18e_oriented_measurements.R

ctrl_col <- seq.int(1L,13L,2L)
mut_col <- ctrl_col + 1L

# Divide each library by its own depth. For a weighted average, remove the
# weights of undefined measurements (e.g., antisense at an intergenic site).
scaled <- function(x,factor) {
  stopifnot(ncol(x) == length(factor),all(is.finite(factor)),all(factor > 0))
  sweep(x,2L,factor,"/")
}
weighted_libraries <- function(x,w) {
  stopifnot(nrow(x) == length(w))
  if (anyNA(x)) {
    denominator <- colSums((!is.na(x))*w)
    x[is.na(x)] <- 0
  } else denominator <- sum(w)
  value <- colSums(x*w)/denominator
  value[is.nan(value)] <- NA_real_
  value
}
effective_sites <- function(w) sum(w)^2/sum(w^2)
log_positive <- function(x) {
  x[!is.na(x) & x <= 0] <- NA_real_
  log2(x)
}

# A row is one metric in all 14 libraries. First take matched differences.
# The interval uses the variation across finite contrasts and t with n−1 df.
# Some log ratios of sparse counts are undefined. Keep usable pair counts
# with each metric. A single remaining observation gives no interval.
paired_effects <- function(measurements) {
  x <- as.matrix(measurements)
  stopifnot(ncol(x) == 14L)
  ctrl <- x[,ctrl_col,drop = FALSE]
  mut <- x[,mut_col,drop = FALSE]
  delta <- mut-ctrl
  positive <- rowSums(delta > 0,na.rm = TRUE)
  delta[!is.finite(delta)] <- NA_real_
  n <- rowSums(!is.na(delta))
  effect <- rowMeans(delta,na.rm = TRUE)
  effect[n < 2] <- NA_real_
  sd <- sqrt(rowSums((delta-effect)^2,na.rm = TRUE)/pmax(n-1L,1L))
  half <- qt(.975,pmax(n-1L,1L))*sd/sqrt(pmax(n,1L))
  observed <- function(z) {
    value <- rowMeans(z,na.rm = TRUE)
    value[rowSums(is.finite(z)) == 0L] <- NA_real_
    value
  }
  data.frame(metric = rownames(x),control = observed(ctrl),mutant = observed(mut),effect,
             lo = effect-half,hi = effect+half,n_pairs = n,n_positive = positive,row.names = NULL)
}
library_values <- function(x,samples) {
  data.frame(metric = rep(rownames(x),each = ncol(x)),sample = rep(samples,nrow(x)),
             value = as.vector(t(x)),row.names = NULL)
}

# Define orientation only where one strand is identifiable. Both inputs
# are matrices with rows in site order. Other rows remain missing.
oriented <- function(plus,minus,strand) {
  keep <- which(strand == "-")
  plus[keep, ] <- minus[keep, ,drop = FALSE]
  plus[!strand %in% c("+","-"), ] <- NA
  plus
}

# Report marginal detection at several raw-count thresholds.
# A missing host assignment contributes zero detected sites but no counts.
detected <- function(d,prefix,nlib) {
  results <- list()
  for (name in prefix) {
    raw <- d[[paste0(name,"_raw")]]
    number <- d[[paste0(name,nlib)]]
    results[[paste0("n_",name,"_any")]] <- sum(raw > 0,na.rm = TRUE)
    results[[paste0("n_",name,"_5in3")]] <- sum(raw >= 5 & number >= 3,na.rm = TRUE)
    results[[paste0("n_",name,"_20in4")]] <- sum(raw >= 20 & number >= 4,na.rm = TRUE)
    results[[paste0("raw_",name)]] <- if (all(is.na(raw))) NA_real_ else sum(raw,na.rm = TRUE)
  }
  as.data.frame(results)
}
