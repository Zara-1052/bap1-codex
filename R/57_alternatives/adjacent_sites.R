# 57_alternatives/adjacent_sites.R
# Within a window choose consecutive sampled CpGs before applying
# coverage requirements. Never create a new pair across a failed site.
source("57_alternatives/pool_assignments.R")
window_neighbors <- function(panel,chosen) {
  selected <- which(chosen)
  left <- head(selected,-1)
  right <- tail(selected,-1)
  same <- panel$chrom[left]==panel$chrom[right] & panel$start[left]==panel$start[right]
  i <- left[same]
  k <- right[same]
  distance <- panel$pos0[k]-panel$pos0[i]
  stopifnot(min(distance)>=2L,max(distance)<500L)
  data.frame(left=i,right=k,distance)
}
# Difference of products eliminates a common local additive shift and
# scale. Each factor comes from a different genotype. Reusing measurements
# at both sites in the same sample could otherwise induce covariance.
local_products <- function(chrom,gap_C,gap_M,neighbor_C,neighbor_M) {
  first <- gap_M*neighbor_C
  second <- gap_C*neighbor_M
  z <- cbind(gap_C,gap_M,neighbor_C,neighbor_M,Mc_times_Cn=first,Cc_times_Mn=second,residual=first-second)
  stopifnot(all(is.finite(z)))
  site_means(chrom,z)
}
directed_pairs <- function(panel,selected) {
  pairs <- window_neighbors(panel,selected)
  data.frame(i=c(pairs$left,pairs$right),k=c(pairs$right,pairs$left),
             separation=rep(pairs$distance,2))
}
