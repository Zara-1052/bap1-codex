# 87_activity_history/history_groups.R
# Define a relative high / low comparison after accounting for P14
# activity and the other normal trajectory. Ties share a mean rank.
conditional_history <- function(target,given,mid_bin,n_strata=10L) {
  rank_fraction <- function(x) rank(x,ties.method="average")/length(x)
  fraction <- ave(given,mid_bin,FUN=rank_fraction)
  within_age <- pmin(n_strata-1L,as.integer(fraction*n_strata))
  stratum <- mid_bin*n_strata+within_age
  percentile <- ave(target,stratum,FUN=rank_fraction)
  group <- (percentile>.8)-(percentile<=.2)
  data.frame(within_age,stratum,percentile,group)
}

# A column is a probability distribution over sites, with zeros for
# the opposite group and for all sites outside the matched comparison.
scale_group <- function(x) {
  if (anyNA(x) || any(x<0) || sum(x)<=0) stop("Group has invalid weight or empty support")
  x/sum(x)
}
indexed_groups <- function(sites,w) {
  atlas <- which(sites$panel=="lineage")
  ix <- atlas[match(w$source_index,sites$source_index[atlas])]
  bad <- which(is.na(ix) | w$chrom!=sites$chrom[ix] | w$center!=sites$center[ix])
  if (length(bad)) {print(w[bad[1],]);stop("History site unmatched")}
  weights <- matrix(0,nrow(sites),2L,dimnames=list(NULL,c("high","low")))
  stopifnot(!anyDuplicated(ix))
  weights[ix,] <- as.matrix(w[c("high","low")])
  stopifnot(all(abs(colSums(weights)-1)<1e-11),min(weights)>=0,
            !any(weights[,1]>0 & weights[,2]>0))
  weights
}
# Select a named pair of columns from the matrix of all comparisons.
history_pair <- function(groups,target,model="all_measured",c_arm=-1,h_arm=-1) {
  k <- which(groups$key$target==target & groups$key$model==model &
               groups$key$c==c_arm & groups$key$h==h_arm)
  if (length(k)!=1) stop("No unique weights for ",target," ",model)
  groups$pairs[[k]]
}
