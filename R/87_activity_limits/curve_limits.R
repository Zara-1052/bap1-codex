# 87_activity_limits/curve_limits.R
# Collapse tied counts. Every occurrence of the same control count
# must receive the same fitted signal. Keep distinct total weights.
support <- function(signal,w) {
  keep <- rowSums(w)>0
  x <- signal[keep]
  weight <- w[keep,,drop=FALSE]
  levels <- sort(unique(x))
  if (any(!is.finite(x)) || min(x)<0 || any(colSums(weight[x>0,,drop=FALSE])<=0))
    stop("Both groups need positive, finite support")
  index <- match(x,levels)
  totals <- rowsum(weight,index,reorder=TRUE)
  list(x=levels,high=totals[,1],low=totals[,2])
}

# Maximize a weighted mean ratio over all order-preserving curves
# whose fractional retention never increases. Scale the first positive
# output to 1. For a proposed ratio t, maximize sum((a - t b) * y).
# Looking backward, a positive remaining coefficient favors the
# largest permissible adjacent rise. Otherwise a flat step is best.
largest_ratio <- function(x,a,b) {
  first <- if (x[1]==0) 2L else 1L
  n <- length(x)
  growth <- c(1,x[-1]/x[-n])
  t <- 1
  for (i in seq_len(100L)) {
    coefficient <- a-t*b
    tail <- coefficient[n]
    step <- rep(1,n)
    if (n>first) for (j in n:(first+1L)) {
      if (tail>0) step[j] <- growth[j]
      tail <- coefficient[j-1]+step[j]*tail
    }
    y <- cumprod(step)
    if (first==2L) y[1] <- as.numeric(coefficient[1]>0)
    ratio <- sum(a*y)/sum(b*y)
    if (abs(ratio-t)<=1e-11*max(1,ratio)) {
      positive <- y[first:n]/x[first:n]
      stopifnot(all(diff(y)>= -1e-9),all(diff(positive)<=1e-10*head(positive,-1)))
      return(list(ratio=ratio,y=y,iterations=i))
    }
    t <- ratio
  }
  stop("No stable extreme after 100 updates")
}
extremes <- function(s,show_curve=FALSE) {
  high <- largest_ratio(s$x,s$high,s$low)
  low <- largest_ratio(s$x,s$low,s$high)
  bound <- log2(c(lower=1/low$ratio,upper=high$ratio))
  raw <- log2(sum(s$x*s$high)/sum(s$x*s$low))
  stopifnot(bound[1]<=min(raw,0)+1e-8,bound[2]>=max(raw,0)-1e-8)
  if (!show_curve) return(bound)
  list(bounds=bound,observed=raw,
       curve=data.frame(count=s$x,high=s$high,low=s$low,lower=low$y,upper=high$y))
}
limits <- function(x,w) extremes(support(x,w))

# Independent formulation. Normalize the denominator to one and
# optimize the numerator as a linear objective. Each adjacent pair
# contributes y_i <= y_next and x_i*y_next <= x_next*y_i.
linear_bounds <- function(s) {
  scipy <- reticulate::import("scipy.optimize",convert=FALSE)
  n <- length(s$x)
  left <- diag(n)[-n,,drop=FALSE]
  right <- diag(n)[-1,,drop=FALSE]
  constraints <- rbind(left-right,s$x[-n]*right-s$x[-1]*left)
  scale <- max(s$high,s$low)
  solve_for <- function(direction) {
    result <- scipy$linprog(direction*s$high/scale,A_ub=constraints,b_ub=rep(0,nrow(constraints)),
       A_eq=matrix(s$low/scale,nrow=1),b_eq=list(1.0),bounds=reticulate::tuple(0.0,NULL),
       method="highs",options=list(dual_feasibility_tolerance=1e-9,primal_feasibility_tolerance=1e-9))
    if (!reticulate::py_to_r(result$success)) stop(reticulate::py_to_r(result$message))
    direction*reticulate::py_to_r(result$fun)
  }
  log2(c(lower=solve_for(1),upper=solve_for(-1)))
}

# Compare real mutant ratios with the range any single control could
# reach. Control bounds replace only the controls in the gap fits.
measured <- function(n,w,m) {
  stopifnot(nrow(n)==nrow(w),ncol(n)==nrow(m),all(abs(colSums(w)-1)<1e-9))
  ctrl <- m$genotype=="ctrl"
  observed <- group_ratio(n,w)
  low <- high <- observed
  for (i in which(ctrl)) {
    fit <- limits(n[,i],w)
    low[i] <- fit[1]
    high[i] <- fit[2]
  }
  total <- data.frame(n_high=sum(w[,1]>0),n_low=sum(w[,2]>0),
      eff_high=1/sum(w[,1]^2),eff_low=1/sum(w[,2]^2),
      ctrl=mean(observed[ctrl]),mut=mean(observed[!ctrl]),
      effect=mean(observed[!ctrl])-mean(observed[ctrl]),
      lo_bound=mean(low[ctrl]),hi_bound=mean(high[ctrl]),
      gap_lower=mean(observed[!ctrl])-mean(low[ctrl]),gap_upper=mean(observed[!ctrl])-mean(high[ctrl]),
      min_mut_minus_max_hi=min(observed[!ctrl])-max(high[ctrl]),
      max_mut_minus_min_lo=max(observed[!ctrl])-min(low[ctrl]))
  list(summary=total,observed=observed,gap_lower=low,gap_upper=high)
}
