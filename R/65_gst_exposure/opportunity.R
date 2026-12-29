# 65_gst_exposure/opportunity.R
# Compare the same positive DNA outcome among GST gains and other
# measured genes. A gene is the unit. Each stratum contributes the
# inverse sum of inverse group sizes, normalized over common strata.
gst_definition <- function(d,flag) {
  keep <- switch(flag,GST_local_gain=d$any_local,
             GST_local_clean_gain=d$any_local_clean,
             GST_assigned_clean_gain=d$any_assigned_clean,
             rep(TRUE,nrow(d)))
  stopifnot(!anyNA(keep),all(!d[[flag]] | keep))
  d[keep,,drop=FALSE]
}

# Preserve the power-of-two cut points across omissions, but recalculate
# common support and mass inside each reduced genome.
opportunity_bins <- function(d,fields) {
  if (!length(fields)) return(rep("all",nrow(d)))
  values <- d[fields]
  stopifnot(all(is.finite(as.matrix(values))),all(as.matrix(values)>0))
  bins <- lapply(values,function(x) sprintf("%02d",floor(log2(x))))
  do.call(paste,c(bins,sep="/"))
}

balance_opportunities <- function(gain,joint,bin,indices=seq_along(gain)) {
  x <- gain[indices]
  y <- joint[indices]
  groups <- bin[indices]
  stopifnot(is.logical(x),is.logical(y),!anyNA(x),!anyNA(y))
  cells <- cbind(a=x & y,b=x & !y,c=!x & y,d=!x & !y)
  counts <- rowsum(1*cells,groups)
  n1 <- counts[,"a"]+counts[,"b"]
  n0 <- counts[,"c"]+counts[,"d"]
  active <- n1>0 & n0>0
  table <- data.frame(bin=rownames(counts),counts,n1,n0,active,row.names=NULL)
  table$mass <- ifelse(active,n1*n0/(n1+n0),0)
  table$mass <- table$mass/sum(table$mass)
  t <- table[active,]
  stopifnot(nrow(t)>0L,abs(sum(t$mass)-1)<1e-12)
  # Equal mass on the gain and comparison sides gives a standardized
  # prevalence for each. The odds below use the Mantel–Haenszel cell
  # products rather than the ratio of two standardized odds.
  p1 <- sum(t$mass*t$a/t$n1)
  p0 <- sum(t$mass*t$c/t$n0)
  mh <- sum(t$a*t$d/(t$n1+t$n0))/sum(t$b*t$c/(t$n1+t$n0))
  summary <- data.frame(eligible=length(indices),gain_coord=sum(t$a),n_gain=sum(t$n1),
       rest_coord=sum(t$c),n_rest=sum(t$n0),pct_gain=100*p1,pct_rest=100*p0,
       gap_pp=100*(p1-p0),log_odd=log(mh),n_strata=nrow(t),
       ess_gain=1/sum(t$mass^2/t$n1),ess_rest=1/sum(t$mass^2/t$n0))
  stopifnot(all(is.finite(as.matrix(summary))))
  list(summary=summary,cells=table)
}

# The original uncertainty interval uses 19 deletions on the log odds
# or percentage-point difference. Pool comparisons are handled separately.
omit_width <- function(x) {
  stopifnot(length(x)==19L,all(is.finite(x)))
  qt(.975,18)*sqrt(18*mean((x-mean(x))^2))
}
estimate_joint <- function(d,flag,outcome,fields) {
  stopifnot(setequal(unique(d$chrom),autosomes))
  bin <- opportunity_bins(d,fields)
  x <- d[[flag]]
  y <- d[[outcome]]
  label <- if (length(fields)) paste(fields,collapse="+") else "none"
  run <- function(omitted) {
    result <- balance_opportunities(x,y,bin,which(d$chrom!=omitted))
    result$summary <- data.frame(flag,outcome,strata=label,omitted,result$summary)
    result$cells$omitted <- omitted
    result
  }
  estimates <- lapply(c("none",autosomes),run)
  summary <- do.call(rbind,lapply(estimates,"[[","summary"))
  tables <- do.call(rbind,lapply(estimates,"[[","cells"))
  full <- summary[1,]
  margin <- omit_width(summary$gap_pp[-1L])
  log_margin <- omit_width(summary$log_odd[-1L])
  full$lo <- full$gap_pp-margin
  full$hi <- full$gap_pp+margin
  full$mh_or <- exp(full$log_odd)
  full$mh_lo <- exp(full$log_odd-log_margin)
  full$mh_hi <- exp(full$log_odd+log_margin)
  cells <- estimates[[1]]$cells
  j <- match(bin,cells$bin)
  mass <- cells$mass[j]/ifelse(x,cells$n1[j],cells$n0[j])
  members <- data.frame(gene=d$gene,bin,gain=x,joint=y,included=cells$active[j],mass)
  stopifnot(all(abs(c(sum(mass[x]),sum(mass[!x]))-1)<1e-12))
  list(effect=full,summary=summary,tables=tables,members=members)
}
