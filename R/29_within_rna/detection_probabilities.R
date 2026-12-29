# 29_within_rna/detection_probabilities.R
# At fixed observed depth a retained count is binomial. Return the
# marginal probability of reaching the cutoff as a percentage.
detection_probability <- function(counts,retained,minimum) {
  stopifnot(ncol(counts)==length(retained),all(counts>=0),all(retained>=0 & retained<=1))
  result <- vapply(seq_along(retained),function(j)
    100*stats::pbinom(minimum-1L,size=counts[,j],prob=retained[j],lower.tail=FALSE),
    numeric(nrow(counts)))
  dimnames(result) <- dimnames(counts)
  stopifnot(all(is.finite(result)),min(result)>=0,max(result)<=100)
  result
}

# Each definition returns one observation per genomic block by sample.
# The two orientations share the same expected depth and testing masks.
detection_metrics <- function(rna,depth,probability=detection_probability) {
  signals <- list()
  for (orientation in c("sense","opposite")) {
    counts <- rna$measurements[[orientation]]
    choices <- list(logHalf=historical_log(counts+.5),logOne=historical_log(counts+1),
                    any=100*(counts>0))
    for (base in c("mapped","old_assigned")) for (minimum in c(1L,2L,5L)) {
      tag <- paste0(base,"_at_least_",minimum)
      keep <- depth[[paste0(base,"_fraction")]]
      choices[[tag]] <- probability(counts,keep,minimum)
    }
    signals[[orientation]] <- choices
  }
  combined <- rna$measurements$sense+rna$measurements$opposite
  chance <- probability(combined,depth$opposite_fraction,1L)
  signals$opposite$constant_fraction <- chance
  signals$opposite$above_constant_fraction <- signals$opposite$any-chance
  signals
}
