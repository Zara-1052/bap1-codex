# 59_cerebellar_dnmt/chromosome_totals.R
# Store counts, sums, regression cross-products and direct signed
# measurements separately. The summaries use different denominators.
source("59_cerebellar_dnmt/sparse_measurements.R")
empty_contribution <- function() {
  list(counts=setNames(numeric(length(dnmt_count_fields)),dnmt_count_fields),
       sums=setNames(numeric(length(dnmt_responses)),dnmt_responses),
       gram=matrix(0,7,13,dimnames=list(dnmt_terms,c(dnmt_terms,dnmt_responses))),
       signed=matrix(0,2,length(oriented_fields),dimnames=list(dnmt_classes,oriented_fields)))
}
# Which of the measured sides is favored by A? Only compare two
# individual levels directly where both are observed in this mouse.
side_totals <- function(q,i,sign) {
  reverse <- sign<0
  high <- cbind(i,1L+as.integer(reverse))
  low <- cbind(i,2L-as.integer(reverse))
  h <- q$measured[high]
  l <- q$measured[low]
  nh <- q$observed[high]
  nl <- q$observed[low]
  both <- nh & nl
  y <- q$y[i,,drop=FALSE]
  c(count=length(i),high_n=sum(nh),low_n=sum(nl),high_mod=sum(h>0),low_mod=sum(l>0),
    high_gt=sum(h[both]>l[both]),low_gt=sum(h[both]<l[both]),tie=sum(h[both]==l[both]),
    high_rate_sum=sum(h),low_rate_sum=sum(l),gap_sum=sum(sign*y[,"gap"]),
    reference_gap_sum=sum(sign*y[,"reference_gap"]),imbalance_sum=sum(sign*y[,"imbalance"]))
}
sparse_contribution <- function(q,mode,eligible) {
  i <- which(eligible)
  results <- empty_contribution()
  if (!length(i)) return(results)
  if (mode=="same_window") {
    results$counts["windows"] <- length(i)
    results$sums["by_window"] <- sum(q$gap[i])
    return(results)
  }
  y <- q$y[i,,drop=FALSE]
  window <- per_window(q$pos[i],y[,"T"])
  results$counts <- colSums(q$counts[i,,drop=FALSE])
  results$counts["windows"] <- length(window$index)
  results$sums <- colSums(y)
  results$sums["by_window"] <- sum(window$value)
  if (mode=="observed") return(results)
  x <- q$x[i,,drop=FALSE]
  results$gram <- crossprod(x,cbind(x,y))
  a <- x[,"A"]
  t <- sign(a)*x[,"TM"]
  masks <- list(aligned=abs(a)>=1 & t>=.5,opposed=abs(a)>=1 & t<= -.5)
  for (name in names(masks)) {
    take <- masks[[name]]
    sums <- side_totals(q,i[take],sign(a[take]))
    if (mode %in% paired_rules)
      stopifnot(sum(sums[c("high_gt","low_gt","tie")])==sum(take),
                abs(sums["gap_sum"]-sums["high_rate_sum"]+sums["low_rate_sum"])<1e-7)
    results$signed[name,] <- sums
  }
  results
}
# For the unselected group the four screens describe the same sites.
# All other masks are recomputed inside each age assignment.
all_contributions <- function(q,mode,sample) {
  rows <- estimates <- list()
  for (group in dnmt_groups) for (screen in age_screens) {
    if (group!="all" || screen=="11") {
      mask <- dnmt_member(q$tags,group,screen)
      value <- sparse_contribution(q,mode,mask)
    }
    j <- length(rows)+1L
    rows[[j]] <- data.frame(mode,group,sample,screen)
    estimates[[j]] <- value
  }
  list(labels=dplyr::bind_rows(rows),estimates=estimates,site=q$site,other=q$other,observed=q$observed)
}
