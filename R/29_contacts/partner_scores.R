# 29_contacts/partner_scores.R
# Aggregate within-promoter pairs on the original contact scale
# before taking log ratios. One promoter contributes one pair.
source("29_contacts/partner_rankings.R")
derived <- c("relative_same","relative_bait","relative_partner")
readouts <- c(channels,derived,"avg_log")

# Average over the first axis, returning a channel × age × sample array.
library_means <- function(values) {
  stopifnot(length(dim(values))==4L,dim(values)[1]>0L)
  means <- colMeans(matrix(values,nrow=dim(values)[1]))
  array(means,dim(values)[-1L],dimnames=dimnames(values)[-1L])
}
# Return both group means plus ten contrasts. The last one gives
# similar weight to weak and very strong contacts on a log scale.
ranked_contact <- function(higher,lower) {
  high <- library_means(higher)
  low <- library_means(lower)
  ratio <- log2(high/low)
  stopifnot(all(is.finite(ratio)))
  result <- array(NA_real_,c(length(readouts),2L,6L),dimnames=list(readouts,age_levels,contact_samples))
  result[channels,,] <- ratio
  for (name in c("same","bait","partner")) {
    result[paste0("relative_",name),,] <- ratio["oe",,]-ratio[paste0("bg_",name),,]
  }
  log_high <- library_means(log2(1+higher[,"oe",,,drop=FALSE]))
  log_low <- library_means(log2(1+lower[,"oe",,,drop=FALSE]))
  result["avg_log",,] <- log_high[1,,]-log_low[1,,]
  list(high=high,low=low,contrast=result)
}
# Last dimension contains the six Hi-C libraries. Return mutant minus
# control for each readout, separately for P13 and adult.
contact_differences <- function(x) {
  stopifnot(length(dim(x))==3L,dim(x)[3]==6L)
  (x[,,4]+x[,,5]+x[,,6])/3-(x[,,1]+x[,,2]+x[,,3])/3
}
# Delete one entire chromosome at a time. Use the full estimate as
# the center and the dispersion of deleted estimates to set the width.
chromosome_interval <- function(deleted,center) {
  k <- nrow(deleted)
  stopifnot(k>=3L,ncol(deleted)==2L)
  residual <- sweep(deleted,2L,colMeans(deleted),"-")
  se <- sqrt((k-1)/k*colSums(residual^2))
  width <- qt(.975,k-1L)*se
  lo <- center-width
  hi <- center+width
  setNames(c(lo[1],hi[1],lo[2],hi[2],min(deleted[,2]),max(deleted[,2]),se[2]),
           c("jack_low","jack_high","jack_adult_low","jack_adult_high","jack_min","jack_max","jack_sd"))
}
# library_estimates is metric × age × sample. deleted has dimensions
# chromosome × metric × age. A scope with too few observed chromosomes
# can still have a defined animal-based estimate.
age_and_region <- function(library_estimates,deleted=NULL) {
  center <- contact_differences(library_estimates)
  values <- lapply(seq_len(dim(library_estimates)[1]),function(i) {
    by_age <- contact_ages(library_estimates[i,,])
    if (!is.null(deleted)) by_age <- c(by_age,chromosome_interval(deleted[,i,],center[i,]))
    as.list(by_age)
  })
  cbind(readout=dimnames(library_estimates)[[1]],rbindlist(values))
}
