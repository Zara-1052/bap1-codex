# 63_chromatin_identity/pooled_odds.R
# Each row is a stratum with counts a,b (test core and flank) and
# c,d (reference core and flank). The Mantel–Haenszel estimate
# preserves each preparation's comparison within its own mark.
pooled_odds <- function(tables) {
  valid <- with(tables,c>0 & d>0 & a+b>0)
  x <- tables[valid,]
  if (!nrow(x)) return(c(estimate=NA_real_,lo=NA_real_,hi=NA_real_,n=0))
  n <- with(x,a+b+c+d)
  r <- x$a*x$d/n
  s <- x$b*x$c/n
  odds <- sum(r)/sum(s)

  # Robins, Breslow and Greenland log-variance estimator.
  p <- (x$a+x$d)/n
  q <- 1-p
  variance <- (sum(p*r)/sum(r)^2 + sum(p*s+q*r)/(sum(r)*sum(s)) +
               sum(q*s)/sum(s)^2)/2
  half <- qnorm(.975)*sqrt(variance)
  c(estimate=odds,lo=exp(log(odds)-half),hi=exp(log(odds)+half),n=nrow(x))
}
