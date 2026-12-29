# 57_alternatives/sparse_change.R
# For a change X, the indicator of a negative change is at least
# 1 - (1 + lambda X)^2 whenever lambda > 0. Use unbiased first and
# second moments under independent binomial measurements of each strand.
source("57_alternatives/pool_assignments.R")
change_moments <- function(p,p2) {
  # The four columns are control favored and other, then mutant
  # favored and other. Correct for each squared probability separately.
  gap <- (p[,3]-p[,4])-(p[,1]-p[,2])
  gap2 <- gap^2+rowSums(p2-p^2)
  odds <- p[,3]*(1-p[,4])*p[,2]*(1-p[,1])-p[,4]*(1-p[,3])*p[,1]*(1-p[,2])
  opposite2 <- 1-2*p+p2
  one_of_each <- p-p2
  odds2 <- p2[,3]*p2[,2]*opposite2[,4]*opposite2[,1]+
           p2[,4]*p2[,1]*opposite2[,3]*opposite2[,2]-2*Reduce("*",as.data.frame(one_of_each))
  list(gap=cbind(gap,gap2),gap_lt_minus1=cbind(gap+.01,gap2+.02*gap+.01^2),odds=cbind(odds,odds2))
}

# A separate estimate retains all read noise in the square. Only that
# version uses an optimized scale. Show signed corrected variances,
# including the case in which division would give a misleading ratio.
fixed_bound <- function(chrom,x,x2,scale) {
  m <- site_means(chrom,cbind(first=x,second=x2,raw_second=x^2))
  first <- m[,1]
  corrected <- m[,2]
  raw <- m[,3]
  stopifnot(all(raw>=corrected),all(raw>first^2))
  raw_scale <- if (scale==5) 1 else 5
  cbind(m,fixed_lower= -2*scale*first-scale^2*corrected,
        signed_variance=corrected-first^2,
        raw_fixed_lower= -2*raw_scale*first-raw_scale^2*raw,
        raw_optimized_lower=pmin(0,first)^2/raw)
}
