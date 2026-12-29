# 29_polycomb/event_rates.R
# Compare observed rates across two disjoint groups of sites. The
# chromosome, not the individual site, is the resampling unit. Use
# inverse-CDF limits for the bounded share of the combined rate, then
# map back to the risk-ratio scale. Zero control rates remain explicit.
source("29_polycomb/chromosome_draws.R")
event_comparison <- function(chrom,case,event,endpoint,population,draws=NULL) {
  stopifnot(length(case)==length(event),length(chrom)==length(case),length(case)>=10L,
            any(case),any(!case),!anyNA(event),!anyNA(case),!anyNA(chrom))
  observations <- cbind(as.integer(case & event),as.integer(case),
                        as.integer(!case & event),as.integer(!case))
  total <- colSums(observations)
  n <- length(unique(chrom))
  if (is.null(draws)) {
    if (n>=5L) draws <- chromosome_draws(chrom,551944L,10000L)
    else {
      sequence <- as.matrix(expand.grid(rep(list(seq_len(n)),n)))
      draws <- vapply(seq_len(n),function(i)rowSums(sequence==i),numeric(nrow(sequence)))
      draws <- matrix(draws,ncol=n,dimnames=list(NULL,sort(unique(chrom),method="radix")))
    }
  }
  counts <- rowsum(observations,chrom)
  boot <- chromosome_totals(observations,chrom,draws)
  boot <- boot[boot[,2L]>0 & boot[,4L]>0,,drop=FALSE]
  p <- boot[,1L]/boot[,2L]
  q <- boot[,3L]/boot[,4L]
  eligible <- p+q>0
  interval <- quantile(p-q,c(.025,.975),names=FALSE)
  ratios <- c(NA_real_,NA_real_)
  if (any(eligible)) {
    relative <- p[eligible]/(p[eligible]+q[eligible])
    limits <- quantile(relative,c(.025,.975),type=1L,names=FALSE)
    ratios <- limits/(1-limits)
  }
  numerator <- total[1L]/total[2L]
  denominator <- total[3L]/total[4L]
  events <- total[1L]+total[3L]
  data.frame(subset=population,endpoint,events_case=total[1L],n_case=total[2L],
      events_other=total[3L],n_other=total[4L],case_rate=numerator,other_rate=denominator,
      diff=numerator-denominator,diff_lo=interval[1L],diff_hi=interval[2L],
      rr=if(denominator>0)numerator/denominator else NA_real_,rr_lo=ratios[1L],rr_hi=ratios[2L],
      nchrom=n,eligible_boot=nrow(boot),nonzero_boot=sum(eligible),
      fraction_events_captured=if(events>0)total[1L]/events else NA_real_,
      n_case_chr=sum(counts[,1L]>0L),n_other_chr=sum(counts[,3L]>0L))
}
