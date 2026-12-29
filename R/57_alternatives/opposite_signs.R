# 57_alternatives/opposite_signs.R
# Select the two signs in animals disjoint from the measured pair.
source("57_alternatives/adjacent_sites.R")
discovery_rates <- function(data,j,mode) {
  k <- 1:4
  chosen <- if (mode=="other_three") k[k!=j] else k[k%%2L!=j%%2L]
  stopifnot(!j %in% chosen)
  pools <- function(x) {
    before <- cbind(rowSums(x[,chosen,1]),rowSums(x[,chosen,2]))
    after <- cbind(rowSums(x[,chosen+4L,1]),rowSums(x[,chosen+4L,2]))
    result <- array(0,c(dim(x)[1],2,2))
    result[,1,] <- before
    result[,2,] <- after
    result
  }
  y <- pools(data$methylated)
  n <- pools(data$depth)
  stopifnot(all(y>=0 & y<=n))
  p <- 100*y/n
  p[n==0] <- NA_real_
  p
}
# Each result has two columns. For the first and third comparisons
# they represent control and mutant. For genotype changes they are
# the two reference strands in their original order.
contrasts_at <- function(z,i,k,test) {
  if (test=="strand") return(z[i,,1]-z[i,,2])
  if (test=="changes") return(z[i,2,]-z[i,1,])
  if (test!="neighbor") stop(test)
  (z[i,,1]+z[i,,2])/2-(z[k,,1]+z[k,,2])/2
}
# Apply the sign and magnitude thresholds to the same two discovery
# observations. Rounding to nine decimals protects exact boundaries.
opposite <- function(discovery,minimum) {
  signs <- round(discovery,9)
  flip <- signs[,1]*signs[,2]<0
  both <- round(pmin(abs(discovery[,1]),abs(discovery[,2])),9)>=minimum
  which(flip & both)
}
