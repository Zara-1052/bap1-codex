# 29_k36_context/forecast_checks.R
# Shared chromosome draws couple a model and its extension.
# Keep raw rates as fractions. Values of Q2 are relative to
# the mean trained on other chromosomes, not the test mean.
source("29_k36_context/forecast_terms.R")
limits <- function(x) if (length(x)) quantile(x,c(.025,.975),names=FALSE) else c(NA_real_,NA_real_)

# AUC is the probability of a higher score in a peak than a
# nonpeak, counting ties as one half. Reduce comparisons by
# chromosome pair so resampling uses intact sets of positives
# and negatives, including pairs from the same chromosome.
peak_auc <- function(positive,score,chr,draws) {
  cases <- which(positive)
  others <- which(!positive)
  gap <- outer(score[cases],score[others],"-")
  wins <- (gap>0)+.5*(gap==0)
  by_case <- rowsum(wins,chr[cases])
  by_pair <- t(rowsum(t(by_case),chr[others]))
  pairs <- matrix(0,19L,19L)
  pairs[as.integer(rownames(by_pair)),as.integer(colnames(by_pair))] <- by_pair
  n <- tabulate(chr[cases],19L)
  m <- tabulate(chr[others],19L)
  boot <- rowSums((draws%*%pairs)*draws)/as.vector((draws%*%n)*(draws%*%m))
  auc <- sum(pairs)/sum(n)/sum(m)
  rank_sum <- (sum(rank(score)[cases])-sum(n)*(sum(n)+1)/2)/sum(n)/sum(m)
  stopifnot(all(is.finite(boot)),abs(auc-rank_sum)<1e-10)
  list(auc=auc,boot=boot)
}

# Compare event rates in the screened and remaining sites.
# Omit the ratio interval if more than 2.5% of draws fail
# to contain an event in both groups.
screen_rate <- function(selected,positive,chr,draws) {
  inside <- selected & positive
  outside <- !selected & positive
  count <- function(mask) as.vector(draws%*%tabulate(chr[mask],19L))
  h <- count(inside)
  l <- count(outside)
  a <- count(selected)
  b <- count(!selected)
  stopifnot(min(a)>0,min(b)>0)
  valid <- h>0 & l>0
  delta <- limits(h/a-l/b)
  ratio <- if (mean(valid)>=.975) (h[valid]/a[valid])/(l[valid]/b[valid]) else numeric()
  bounds <- limits(ratio)
  high <- sum(inside)/sum(selected)
  low <- sum(outside)/sum(!selected)
  info <- data.table(high=sum(selected),low=sum(!selected),high_count=sum(inside),low_count=sum(outside),
       high_fraction=high,low_fraction=low,difference=high-low,difference_low=delta[1L],difference_high=delta[2L],
       ratio=if (low>0) high/low else NA_real_,ratio_low=bounds[1L],ratio_high=bounds[2L],
       valid_ratio_draws=sum(valid),captured=if (any(positive)) sum(inside)/sum(positive) else NA_real_)
  list(info=info,share=ifelse(h+l>0,h/(h+l),NA_real_))
}

# Hash the site ID only as a secondary sort key. Retain both
# ends of the possible number of captured peaks when a tie
# straddles the last allowed rank.
top_fraction <- function(score,case,hash,n) {
  i <- order(-score,hash,method="radix")
  boundary <- score[i[n]]
  tied <- score==boundary
  selected <- logical(length(score))
  selected[i[seq_len(n)]] <- TRUE
  accepted <- sum(tied & selected)
  fixed <- sum(case & score>boundary)
  list(top=selected,tied=tied,threshold=boundary,accepted=accepted,
       lower=fixed+max(0,accepted-sum(tied & !case)),upper=fixed+min(accepted,sum(tied & case)))
}
# Resample the difference of paired metrics in each bootstrap.
extension_gain <- function(base,extended,cases) {
  q <- limits(extended$q_draw-base$q_draw)
  auc <- limits(extended$auc_draw-base$auc_draw)
  captured <- limits(extended$captured_draw-base$captured_draw)
  added <- sum(extended$selected & cases)-sum(base$selected & cases)
  data.table(gain_Q2=extended$q-base$q,gain_Q2_low=q[1L],gain_Q2_high=q[2L],
           gain_auc=extended$auc-base$auc,gain_auc_low=auc[1L],gain_auc_high=auc[2L],
           extra_captured=added,gain_fraction=added/sum(cases),gain_fraction_low=captured[1L],
           gain_fraction_high=captured[2L],chrom_improved=sum(extended$error<base$error))
}
