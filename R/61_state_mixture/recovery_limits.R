# 61_state_mixture/recovery_limits.R
# At a proposed optimal ratio r, increasing a location's multiplier
# helps if younger - r*mature is positive. Every extremum thus lies
# at a cutoff in the ordering of the younger/mature ratios.
recovery_cutoff <- function(younger,mature,largest) {
  stopifnot(sum(younger)>0,sum(mature)>0,min(younger,mature)>=0)
  ratio <- rep(Inf,length(mature))
  positive <- mature>0
  ratio[positive] <- younger[positive]/mature[positive]
  i <- order(ratio,method="radix")
  if (largest) i <- rev(i)
  # Prefix length zero represents assigning every site its lower bound.
  accumulate <- function(x) c(0,array_from_file(np_balance$add$accumulate(array(x[i]))))
  y <- accumulate(younger)
  m <- accumulate(mature)
  function(multiplier) {
    stopifnot(multiplier>=1)
    values <- (tail(y,1)+(multiplier-1)*y)/(tail(m,1)+(multiplier-1)*m)
    k <- if (largest) which.max(values) else which.min(values)
    list(value=values[k],number=k-1L)
  }
}
recovery_upper <- function(maximize_a,minimize_b,multiplier,fraction) {
  a <- maximize_a(multiplier)
  b <- minimize_b(multiplier)
  value <- log2((1-fraction+fraction*a$value)/(1-fraction+fraction*b$value))
  list(value=value,n_a=a$number,n_b=b$number)
}
recovery_threshold <- function(maximize_a,minimize_b,fraction,target) {
  feasible <- function(f) recovery_upper(maximize_a,minimize_b,f,fraction)$value>=target
  low <- 1
  high <- 2
  if (feasible(low)) return(low)
  while (high<1e5 && !feasible(high)) high <- high*2
  if (!feasible(high)) return(Inf)
  for (k in 1:36) {
    mid <- (low+high)/2
    if (feasible(mid)) high <- mid else low <- mid
  }
  stopifnot(feasible(high))
  high
}
