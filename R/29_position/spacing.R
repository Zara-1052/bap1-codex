# 29_position/spacing.R
# Distinguish the spacing of possible scores from adjustment
# of individual library distributions. Only the four selecting
# columns enter the pooled empirical distribution.
source("29_position/scale_outcomes.R")
spacing_rules <- c("usual","pooled_rank","standard_log","rank","rank_baseline")
convert_spacing <- function(x) {
  stopifnot(ncol(x)==4L)
  uniform <- apply(x,2L,mid_percentile)
  pooled <- matrix(mid_percentile(as.vector(x)),nrow(x),ncol(x))
  values <- sort(as.vector(x))
  support <- (seq_along(values)-.5)/length(values)
  inverse <- function(score) {
    y <- approx(support,values,xout=as.vector(score),rule=2L,ties="ordered")$y
    matrix(y,nrow(score),ncol(score))
  }
  common_log <- inverse(uniform)
  stopifnot(max(abs(inverse(pooled)-x))<1e-12)
  for (j in 1:4) {
    i <- order(x[,j])
    stopifnot(min(diff(common_log[i,j]))>=0,min(diff(pooled[i,j]))>=0)
  }
  list(usual=x,pooled_rank=pooled,standard_log=common_log,rank=uniform)
}
# Population-standard deviation in one assay column.
amplitude <- function(x) sqrt(mean((x-mean(x))^2))

# Each selection term compares a pair of representations.
# Averaging both paths through the four possible score
# distributions separates spacing and standardization.
spacing_comparisons <- rbind(
  total=c(-1,0,0,0,1),
  spacing=c(-.5,.5,-.5,.5,0),
  standardization=c(-.5,-.5,.5,.5,0),
  control_scale=c(0,0,0,-1,1),
  rank_minus_log_at_shared_distribution=c(0,0,-1,1,0),
  pooled_rank_minus_log=c(-1,1,0,0,0),
  standard_log_minus_log=c(-1,0,1,0,0),
  rank_minus_pooled_rank=c(0,-1,0,1,0))
colnames(spacing_comparisons) <- spacing_rules
stopifnot(all(rowSums(spacing_comparisons)==0),
     all(spacing_comparisons["total",]==colSums(spacing_comparisons[c("spacing","standardization","control_scale"),])))
spacing_terms <- rbind(diag(length(spacing_rules)),spacing_comparisons)
rownames(spacing_terms)[1:5] <- spacing_rules
