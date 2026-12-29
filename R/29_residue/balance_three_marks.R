# 29_residue/balance_three_marks.R
# Match the declines and surrounding context after nomination.
# A verified site can carry different mass in each selection.
source("29_residue/three_mark_inputs.R")

# The overlap model must retain common support. Preserve
# every failed cutoff and split, including its reason.
marker_fit <- function(x,high,low,fields,method) {
  if (!any(high) || !any(low)) balance_failure("No eligible sites")
  if (method=="raw") return(list(weights=cbind(high/sum(high),low/sum(low)),smd=NA_real_))
  if (min(sum(high),sum(low))<20L) balance_failure("Fewer than 20 observations in at least one group")
  use <- high | low
  design <- as.matrix(x[use,..fields])
  fit <- overlap_weights(high[use],design)
  weights <- matrix(0,nrow(x),2L)
  weights[use,] <- cbind(fit$high,fit$low)
  effective <- 1/colSums(weights^2)
  if (min(effective)<20 || max(weights)>.15)
    balance_failure(sprintf("Concentrated weights, minimum effective size %.3f, maximum %.4f",min(effective),max(weights)))
  list(weights=weights,smd=max(abs(fit$balance$weighted_smd)))
}

# Summarize the reserved signals and threshold concordance at
# a fixed nomination. All assignments enter the site frequency.
marker_support <- function(x,w,stamp,sites,groups,confirmed,directions,terms) {
  measurements <- as.data.table(crossprod(w,as.matrix(x)))
  if (stamp$method=="adjusted") {
    delta <- as.numeric(measurements[1L,..terms])-as.numeric(measurements[2L,..terms])
    stopifnot(max(abs(delta))<1e-7)
  }
  stats <- rbindlist(lapply(seq_along(residue_arms),function(j) {
    arm <- residue_arms[j]
    use <- groups==arm
    held <- confirmed==arm
    same <- directions==arm
    stopifnot(abs(sum(w[,j])-1)<1e-10,all(w[!use,j]==0))
    data.table(arm,n=sum(use),n_held=sum(use & held),n_held_sign=sum(use & same),
            min_genic=sum(sites$in_760[use]),held_weighted=sum(w[,j]*held),
            held_sign_weighted=sum(w[,j]*same),effective=1/sum(w[,j]^2),max_weight=max(w[,j]))
  }))
  cbind(stamp,stats,measurements)
}
balance_markers <- function(i,measurements,phase) {
  plan <- measurements$plans[[i]]
  key <- assignment_key(i,plan)
  x <- measurements$base
  if (phase=="ub") x <- cbind(x,measurements$extra)
  terms <- c(names(x),"other_k","use_me1","use_tri")
  x <- cbind(x,split_measurements(measurements,plan))
  stopifnot(all(is.finite(as.matrix(x))))
  same_sign <- three_groups(x$held_me1,x$held_tri,x$held_k,cuts$sign)
  support <- selected <- failed <- list()
  for (cut_name in names(cuts)) {
    bound <- cuts[[cut_name]]
    groups <- three_groups(x$use_me1,x$use_tri,x$use_k,bound)
    held <- three_groups(x$held_me1,x$held_tri,x$held_k,bound)
    h <- groups=="higher"
    l <- groups=="lower"
    for (method in c("raw","adjusted")) {
      selection <- paste(cut_name,method,sep="_")
      tag <- cbind(cut=cut_name,method=method,key)
      fit <- tryCatch(marker_fit(x,h,l,terms,method),BalanceFailure=function(e)e)
      if (inherits(fit,"BalanceFailure")) {
        failed[[selection]] <- cbind(tag,n_high=sum(h),n_low=sum(l),reason=conditionMessage(fit))
        next
      }
      support[[selection]] <- marker_support(x,fit$weights,cbind(tag,max_smd=fit$smd),
                                    measurements$sites,groups,held,same_sign,terms)
      selected[[selection]] <- fit$weights
    }
  }
  list(support=rbindlist(support),failed=rbindlist(failed),terms=terms,weights=selected)
}
