# 29_visibility/weighted_events.R
# Return event probabilities under two fixed unit-mass arms,
# whole-chromosome intervals and the influence of each event.
# One site can have positive mass in both arms after pooling.
source("29_polycomb/chromosome_draws.R")
weighted_event <- function(d,w,event,stamp,draws) {
  stopifnot(nrow(d)==length(event),all(event %in% 0:1),nrow(w)==nrow(d),ncol(w)==2L,
     all(w>=0 & w<1),max(abs(colSums(w)-1))<1e-8)
  p <- as.numeric(crossprod(w,event))
  contribution <- w*event
  fraction <- matrix(0,nrow(d),2L)
  arm <- function(j,label) {
    weight <- w[,j]
    occurs <- weight>0 & event==1L
    part <- fraction[,j]
    stats <- data.table(all=sum(weight>0),events=sum(occurs),ess=1/sum(weight^2),
        event_ess=if (p[j]>0) 1/sum(part^2) else 0,
        fraction=p[j],max_event_fraction=if (p[j]>0) max(part) else NA_real_)
    setnames(stats,paste0(label,"_",names(stats)))
    stats
  }
  for (j in 1:2) if (p[j]>0) fraction[,j] <- contribution[,j]/p[j]
  # Drop a single position and divide by the remaining arm mass,
  # keeping all other unnormalized weights fixed.
  removed <- (matrix(p,nrow(w),2L,byrow=TRUE)-contribution)/(1-w)
  stopifnot(min(removed)> -1e-8,max(removed)<1+1e-8)
  without <- removed[,1L]-removed[,2L]
  rate <- chromosome_totals(contribution,d$chrom,draws)/chromosome_totals(w,d$chrom,draws)
  stopifnot(all(is.finite(rate)))
  gap <- quantile(rate[,1L]-rate[,2L],c(.025,.975),names=FALSE)
  positive <- rate[,1L]>0 & rate[,2L]>0
  # Report a ratio interval only if both arms have events in
  # at least 97.5% of the draws. Leave missing limits explicit.
  ci <- c(NA_real_,NA_real_)
  if (mean(positive)>=.975) ci <- quantile(rate[positive,1L]/rate[positive,2L],c(.025,.975),names=FALSE)
  results <- cbind(stamp,arm(1L,"high"),arm(2L,"low"),
     diff=p[1L]-p[2L],min_without=min(without),max_without=max(without),
     ratio=if (p[2L]>0) p[1L]/p[2L] else NA_real_,
     chr_diff_low=gap[1L],chr_diff_high=gap[2L],ratio_low=ci[1L],ratio_high=ci[2L],
     positive_draws=sum(positive),draws=length(positive),
     high_chrom=uniqueN(d$chrom[fraction[,1L]>0]),low_chrom=uniqueN(d$chrom[fraction[,2L]>0]))
  i <- which(event==1)
  details <- NULL
  if (length(i)) {
    keep <- intersect(c("landmark","chrom","center","hidden"),names(d))
    details <- cbind(d[i,..keep],stamp,high=w[i,1],low=w[i,2],
          fraction_high=fraction[i,1],fraction_low=fraction[i,2],diff_without=without[i])
  }
  list(results=results,sites=details)
}
