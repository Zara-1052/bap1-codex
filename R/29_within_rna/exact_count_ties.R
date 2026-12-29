# 29_within_rna/exact_count_ties.R
# A zero in the within-gene change can be proved without a numerical
# tolerance. Check each retained pair separately, independent of weight.

# Store successive groups of six decimal digits. Each factor in the
# log-density comparison is an integer 2*count+1 or count+1. While the
# full products can exceed 2^53, each individual multiplication and
# carried remainder below is an exactly representable integer.
integer_products <- function(x) {
  base <- 1e6
  stopifnot(min(x)>=1,max(x)<base,all(x==floor(x)),base^2<2^53)
  digits <- matrix(0,nrow(x),ncol(x)+1L)
  digits[,1L] <- 1
  for (j in seq_len(ncol(x))) {
    carry <- numeric(nrow(x))
    for (k in seq_len(j)) {
      product <- digits[,k]*x[,j]+carry
      carry <- floor(product/base)
      digits[,k] <- product-carry*base
    }
    digits[,j+1L] <- carry
  }
  digits
}

# Average logs over seven mutant and seven control libraries. Equal
# products imply equal log changes. The factor of two and each width
# cancel between genotypes. Compare integers before any logarithms.
same_log_change <- function(counts,h,l,offset) {
  x <- if (offset==.5) 2*counts+1 else counts+1
  before <- seq_len(ncol(x)%/%2L)
  after <- before+length(before)
  lhs <- cbind(x[h,after,drop=FALSE],x[l,before,drop=FALSE])
  rhs <- cbind(x[l,after,drop=FALSE],x[h,before,drop=FALSE])
  rowSums(integer_products(lhs)!=integer_products(rhs))==0
}
# For a pooled-ratio readout the sign tally describes the difference
# of each gene's two input densities. Compare the two signed count
# sums after cross-multiplying their respective length denominators.
same_density_change <- function(counts,h,l,bp) {
  n <- ncol(counts)%/%2L
  change <- rowSums(counts[,n+seq_len(n)]-counts[,seq_len(n)])
  stopifnot(max(abs(change))*max(bp)<2^53)
  change[h]*bp[l]==change[l]*bp[h]
}

# Equal counts in all corresponding libraries give identical detection
# probabilities. So do counts below the cutoff, or counts reaching it
# when every pair is retained. Otherwise leave the probabilities
# distinct even if the computed upper tails round to the same value.
same_expected_detection <- function(counts,h,l,retained,minimum) {
  high <- counts[h,,drop=FALSE]
  low <- counts[l,,drop=FALSE]
  certain <- matrix(retained==1,nrow=length(h),ncol=length(retained),byrow=TRUE)
  rowSums(high==low | (high<minimum & low<minimum) |
           (certain & high>=minimum & low>=minimum))==ncol(counts)
}

# One result vector per readout. The annotation filter is applied
# subsequently because different assignments can survive each filter.
tie_tests <- function(pairs,rna) {
  h <- pairs$h
  l <- pairs$l
  bp <- rna$blocks$intron_bp
  results <- list()
  for (label in names(rna$measurements)) {
    x <- rna$measurements[[label]]
    a <- same_log_change(x,h,l,.5)
    checks <- list(meanlog=a,ratio=same_density_change(x,h,l,bp))
    if (label %in% c("sense","opposite")) {
      checks$logHalf <- a
      checks$logOne <- same_log_change(x,h,l,1)
      reliable <- 1*(x>0)
      checks$any <- same_density_change(reliable,h,l,rep(1,nrow(x)))
      for (base in c("mapped","old_assigned")) for (k in c(1L,2L,5L)) {
        n <- rna$validation[[base]]
        tag <- paste0(base,"_at_least_",k)
        checks[[tag]] <- same_expected_detection(x,h,l,min(n)/n,k)
      }
      if (label=="opposite") {
        combined <- rna$measurements$sense+x
        fraction <- colSums(x)/colSums(combined)
        checks$constant_fraction <- same_expected_detection(combined,h,l,fraction,1L)
        checks$above_constant_fraction <- checks$constant_fraction & checks$any
      }
    }
    results[[label]] <- checks
  }
  results
}
