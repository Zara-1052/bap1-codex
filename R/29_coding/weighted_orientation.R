# 29_coding/weighted_orientation.R
source("29_coding/gene_influence.R")
source("29_coding/nominate_blocks.R")
orientation_summary <- function(d,pair,x) {
  fit <- orientation_fit(d,pair,x)
  h <- pair$h
  l <- pair$l
  w <- block_masses(d,pair,fit$weight)
  report <- data.table(n=length(h),n_nearer=sum(h<l),mass_nearer=sum(fit$weight[h<l]),
       ess=fit$ess,max_weight=max(fit$weight),smd=fit$maximum,
       mean_separation=sum(fit$weight*abs(d$ordinal[h]-d$ordinal[l]))*block_width)
  list(weights=w,info=report)
}
# For one label assignment, select extreme internal blocks, compare
# their position and sequence composition, then retain their weights.
choose_internal <- function(d,score,control) {
  pair <- block_pair(d,"internal",score)
  stopifnot(all(score[pair$h]>score[pair$l]),length(pair$h)==1451L,
            !anyDuplicated(d$id[pair$h]))
  design <- features(d,c("midpoint","GC","CG","hidden","unresolved","bp","first","last"),control)
  fit <- orientation_summary(d,pair,design)
  fit$info[,training:=sum((fit$weights[,1L]-fit$weights[,2L])*score)]
  fit
}
# Two outcome scales for each age, in samples ordered controls first.
contrasts_by_age <- function(profiles,w) {
  results <- list()
  for (age in c("early","adult")) {
    y <- profiles$signal[[age]]
    totals <- crossprod(w,y)
    results[[paste0(age,"_ratio")]] <- log2(totals[1L,]/totals[2L,])
    results[[paste0(age,"_meanlog")]] <- as.vector(crossprod(w[,1L]-w[,2L],log2(y+.025)))
  }
  results
}
# Compare an averaged assignment using only measurements independent
# of the marker that selected or constrained the two sides.
assess_weights <- function(profiles,w,tag,readouts,draws) {
  index <- seq_len(nrow(w))
  spec <- list(tag=tag,weights=arm_table(profiles$blocks,w))
  source <- profiles
  source$signal <- source$signal[readouts]
  measure_pair(source,spec,draws)
}
