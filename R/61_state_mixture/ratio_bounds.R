# 61_state_mixture/ratio_bounds.R
# The same two normal mixtures must explain both response profiles.
# This is more restrictive than taking two unrelated marginal extrema.

# Normalize the projected control level at one target to 1. Maximizing
# the projected mutant level now maximizes that target's fold change.
# The extrema repeatedly become new constraints. Preserve each binary64
# dot product and log2 before the next solve. One row from two profiles
# in column-major order is strided, whereas a single profile is contiguous.
inner_product <- function(a,b) reticulate::py_to_r(np_lp$dot(array(a),array(b)))
log_fold <- function(x,profile,pair_row=FALSE) {
  j <- seq_along(profile)
  if (pair_row) {
    row <- reticulate::r_to_py(rbind(profile,profile),convert=FALSE)[0L]
    signal <- function(y) reticulate::py_to_r(np_lp$dot(row,array(y)))
  } else signal <- function(y) inner_product(profile,y)
  reticulate::py_to_r(np_lp$log2(signal(x[-j])/signal(x[j])))
}
optimize_fold <- function(A,profile,maximize=TRUE) {
  zero <- rep(0,length(profile))
  x <- solve_linear(A,c(zero,profile),c(profile,zero),maximize)
  list(value=log_fold(x,profile),weights=x)
}

# For a desired maximum u - w, optimize u with a cap on w. Every
# cap also yields an attainable difference. The upper bound subtracts
# the smallest possible w on the interval. Split the least resolved
# interval first until no remaining one can improve the answer by tolerance.
bound_difference <- function(low,high,solve_cap,tolerance) {
  search <- data.frame(low=low,high=high+2e-8,upper=Inf)
  best <- -Inf
  n <- 0L
  repeat {
    j <- order(-search$upper,search$low,search$high)[1]
    if (search$upper[j]<=best+tolerance) break
    a <- search$low[j]
    b <- search$high[j]
    search <- search[-j,,drop=FALSE]
    intervals <- if (!n) c(a,b) else c(a,(a+b)/2,b)
    for (k in seq_len(length(intervals)-1L)) {
      lower <- intervals[k]
      upper <- intervals[k+1L]
      fit <- solve_cap(upper)
      n <- n+1L
      stopifnot(fit$w<=upper+solver_tolerance)
      if (fit$u-fit$w>best) {
        best <- fit$u-fit$w
        witness <- fit$weights
      }
      search[nrow(search)+1L,] <- c(lower,upper,fit$u-lower)
    }
    if (n>30000L) stop("Maximum unresolved after ",n," solutions")
  }
  list(bound=max(best,max(search$upper))+solver_tolerance,attained=best,weights=witness,n=n)
}

# Return the upper bound and one feasible value for log2 fold(A) - log2 fold(B).
bound_ratio <- function(A,p,q,tolerance=.004) {
  low <- optimize_fold(A,q,FALSE)$value
  high <- optimize_fold(A,q,TRUE)$value
  stopifnot(high>=low-solver_tolerance)
  at_cap <- function(cap) {
    row <- c(-reticulate::py_to_r(np_lp$exp2(cap))*q,q)
    fit <- optimize_fold(rbind(A,row),p)
    list(u=fit$value,w=log_fold(fit$weights,q,pair_row=TRUE),weights=fit$weights)
  }
  bound_difference(low,high,at_cap,tolerance)
}

# To bound a decrease, maximize the increase in the complementary classes.
# Control and mutant totals must each be normalized for a weight difference.
bound_change <- function(A,member,positive=TRUE,tolerance=.002) {
  stopifnot(all(member %in% c(0,1)))
  if (!positive) member <- 1-member
  zero <- rep(0,length(member))
  one <- rep(1,length(member))
  old <- c(member,zero)
  new <- c(zero,member)
  control <- c(one,zero)
  mutant <- c(zero,one)
  low <- inner_product(old,solve_linear(A,old,control,FALSE))
  high <- inner_product(old,solve_linear(A,old,control,TRUE))
  at_cap <- function(cap) {
    x <- solve_linear(rbind(A,old-cap*control),new,mutant)
    list(u=inner_product(new,x)/inner_product(mutant,x),w=inner_product(old,x)/inner_product(control,x),weights=x)
  }
  bound_difference(low,high,at_cap,tolerance)
}
