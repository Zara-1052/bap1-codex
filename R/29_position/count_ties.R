# 29_position/count_ties.R
# A count-defined tie is exact. No fitted difference is rounded
# to zero. Integer products below 2^53 can be represented exactly
# as R doubles. Refuse larger intermediates in this proof.
safe_product <- function(a,b) {
  stopifnot(all(is.finite(a)),all(is.finite(b)),all(a==trunc(a)),all(b==trunc(b)))
  z <- a*b
  if (any(abs(z)>=2^53)) stop("Count ratio exceeds the exact integer range")
  z
}
common_factor <- function(a,b) {
  a <- abs(a)
  b <- abs(b)
  while (b!=0) {
    rest <- a%%b
    a <- b
    b <- rest
  }
  a
}
# A share is h/(h+l) after correcting for retained width.
# Zero total has the prespecified neutral share 1/2.
# Sum signed shares using reduced integer fractions. Both
# groups must have equal numbers of observations.
exact_difference <- function(upper,lower,signs) {
  stopifnot(length(upper)==length(lower),length(signs)==length(lower),
            all(signs %in% c(-1,1)),sum(signs)==0)
  numerator <- 0
  denominator <- 1
  for (i in seq_along(signs)) {
    a <- upper[i]
    b <- a+lower[i]
    if (b>=2^53) stop("Insufficient exact integer range in a denominator")
    if (b==0) {
      a <- 1
      b <- 2
    }
    factor <- common_factor(a,b)
    a <- signs[i]*a/factor
    b <- b/factor
    factor <- common_factor(denominator,b)
    term1 <- safe_product(numerator,b/factor)
    term2 <- safe_product(a,denominator/factor)
    if (abs(term1)+abs(term2)>=2^53) stop("Insufficient exact range in a sum")
    numerator <- term1+term2
    denominator <- safe_product(denominator,b/factor)
    factor <- common_factor(numerator,denominator)
    numerator <- numerator/factor
    denominator <- denominator/factor
  }
  c(numerator=unname(numerator),denominator=unname(safe_product(denominator,sum(signs>0))))
}
# Compute the share directly for every selected pair and library.
# The sample-specific depth cancels, even for unequal block widths.
count_fraction <- function(n,bp,h,l) {
  stopifnot(all(n>=0),all(bp>0))
  upper <- safe_product(n[h,,drop=FALSE],bp[l])
  lower <- safe_product(n[l,,drop=FALSE],bp[h])
  total <- upper+lower
  stopifnot(max(total)<2^53)
  value <- upper/total
  value[total==0] <- .5
  list(upper=upper,lower=lower,share=100*value,order=50*(1+sign(upper-lower)))
}
