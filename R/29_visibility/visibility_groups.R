# 29_visibility/visibility_groups.R
# The four comparisons have different denominators. Use each
# restriction before defining the appropriate contrast population.
source("29_raw/summit_fragments.R")
source("29_visibility/visibility.R")
visible_events <- list(joint=c("relative_new","cross","cross_both","GT1","ring_gain"),
   acquired=c("ring_gain","reproducible","map30_both_strict","map30_plus"),
   K36_given_P12=c("relative_new","cross","GT1"),P12_given_K36=c("relative_new","cross","GT1"))
visible_groups <- function(x) {
  keep <- function(rows,case) {
    d <- x[which(rows)]
    d[,case:=case[which(rows)]]
    d
  }
  all <- rep(TRUE,nrow(x))
  list(joint=keep(all,x$joint),acquired=keep(all,x$relative_new),
       K36_given_P12=keep(x$early==3L,x$k36==1L),
       P12_given_K36=keep(x$k36==1L,x$early==3L))
}
visible_designs <- list(raw=character(),context=ring_context,ring_base=c(ring_context,"earlier_ctrl","me3_c"),
      ring_k36=c(ring_context,"earlier_ctrl","me3_c","k36me2_d","e_me3_d"))
visible_ring <- paste0("primary_",rep(c("c","m"),each=3),0:2)
visibility_arms <- function(d,model,adjusted) {
  fields <- visible_designs[[model]]
  if (adjusted) fields <- c(fields,visibility_fields)
  x <- if (length(fields)) as.matrix(d[,..fields]) else matrix(0,nrow(d),0L)
  fit <- overlap_weights(d$case,x)
  list(first=fit$high,second=fit$low,terms=fields,
       worst=max(c(0,abs(fit$balance$weighted_smd))))
}
# Jackknife the natural logarithm of a ratio. A zero arm with
# undefined relative change has no finite interval to report.
visibility_limits <- function(profile,ratio) {
  if (any(!is.finite(profile))) return(c(NA_real_,NA_real_))
  if (ratio) {
    stopifnot(all(profile>0))
    profile <- log(profile)
  }
  x <- profile[-1L]
  n <- length(x)
  error <- sqrt((n-1)/n*sum((x-mean(x))^2))
  limits <- profile[1L]+c(-1,1)*qt(.975,n-1)*error
  if (ratio) exp(limits) else limits
}
