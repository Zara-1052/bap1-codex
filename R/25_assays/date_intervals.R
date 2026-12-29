# 25_assays/date_intervals.R
# x is one log2 mutant-minus-control contrast per independent unit.
# Take all 2^n sign assignments, not a Monte Carlo approximation.
# A two-sided sign test can attain no smaller P than 2 / 2^n.
date_inference <- function(x,weight,label) {
  n <- length(x)
  stopifnot(length(weight)==n,n>=2L,all(weight>0),all(is.finite(x)))
  center <- mean(x)
  h <- qt(.975,n-1L)*sd(x)/sqrt(n)
  average <- weighted.mean(x,weight)
  s2 <- sum(weight*(x-average)^2)/(n-1L)
  wh <- qt(.975,n-1L)*sqrt(s2/sum(weight))
  leave_out <- vapply(seq_len(n),function(i)mean(x[-i]),0)
  signs <- as.matrix(expand.grid(rep(list(c(1,-1)),n)))
  flips <- as.numeric(signs%*%x)/n
  test <- mean(abs(flips)>=abs(center)-1e-12)
  summary <- data.table(quantity=label,n=n,values=paste(sprintf("%+.4f",x),collapse=","),
            mean=center,sd=sd(x),t_lo=center-h,t_hi=center+h,t_p=t.test(x)$p.value,
            weighted_mean=average,weighted_lo=average-wh,weighted_hi=average+wh,
            loo_min=min(leave_out),loo_max=max(leave_out),
            signflip_p=test,signflip_floor=2/2^n)
  list(summary=summary,values=x,weight=weight,leave_out=leave_out,signs=signs,means=flips)
}
