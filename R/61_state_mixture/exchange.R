# 61_state_mixture/exchange.R
# Solve 2^effect = (1 + q*d1)/(1 + q*d2). The allowed exchange q cannot
# exceed the signal present in the source class before replacement.
exchange_root <- function(effect,d) {
  fold <- 2^effect
  divisor <- d[1]-fold*d[2]
  if (abs(divisor)<=1e-8) return(NA_real_)
  (fold-1)/divisor
}

# Given two rows of state means, solve for a single exchanged fraction
# and the range of allowable fractions within the laboratory interval.
single_exchange <- function(base,source,donor,profile,estimate) {
  initial <- as.vector(profile%*%base)
  d <- (profile[,donor]-profile[,source])/initial
  limit <- base[source]
  full <- log2((1+limit*d[1])/(1+limit*d[2]))
  q <- exchange_root(estimate$effect,d)
  interval <- c(estimate$lo,estimate$hi)
  possible <- max(estimate$lo,min(0,full))<=min(estimate$hi,max(0,full))
  lower <- upper <- NA_real_
  if (possible) {
    if (full<0) interval <- rev(interval)
    lower <- if (estimate$lo<=0 && estimate$hi>=0) 0 else exchange_root(interval[1],d)
    upper <- if (estimate$lo<=full && estimate$hi>=full) limit else exchange_root(interval[2],d)
    stopifnot(lower>= -1e-8,upper<=limit+1e-8,lower<=upper+1e-8)
  }
  if (is.finite(q) && q>=0 && q<=limit) {
    changed <- base
    changed[source] <- changed[source]-q
    changed[donor] <- changed[donor]+q
    y <- expected_fold(profile,base,changed)
    stopifnot(abs(y[1]-y[2]-estimate$effect)<1e-9)
  } else q <- NA_real_
  data.frame(max_exchange=limit,full_exchange=full,q_point=q,q_min=lower,q_max=upper,
             within_interval=possible,row.names=NULL)
}
starting_mixture <- function(origin,states) {
  base <- setNames(rep(0,length(state_names)),state_names)
  base["P63mat"] <- if (origin=="pure") 1 else .9
  if (origin=="mixed") {
    z <- tapply(states$anchor_signal,states$state,sum)[other_states]
    base[other_states] <- .1*z/sum(z)
  }
  stopifnot(abs(sum(base)-1)<1e-12)
  base
}
