# 61_state_mixture/state_lp.R
# Each row of A encodes A %*% x <= 0. Every state weight is nonnegative.
# HiGHS supplies the linear programming solver. R defines every state,
# constraint, normalization, stopping rule and test of the solution.
source("shared/formats.R")
solver <- reticulate::import("scipy.optimize",convert=FALSE)
# The arithmetic library is used only for numerical primitives. Several
# equally active marker limits can differ at the last binary digit.
np_lp <- reticulate::import("numpy",convert=FALSE)
solver_settings <- list(threads=1L,primal_feasibility_tolerance=1e-8,dual_feasibility_tolerance=1e-8)
solver_tolerance <- 1e-6

# Maximize objective %*% x subject to the chosen normalization dot(x,scale)=1.
solve_linear <- function(A,objective,scale,maximize=TRUE) {
  stopifnot(ncol(A)==length(objective),length(scale)==length(objective),all(is.finite(A)))
  cost <- if (maximize) -objective else objective
  run <- function(method) solver$linprog(unname(cost),A_ub=unname(A),b_ub=array(0,nrow(A)),
    A_eq=matrix(scale,nrow=1L),b_eq=list(1),method=method,options=solver_settings)
  fit <- run("highs-ds")
  if (reticulate::py_to_r(fit$status)==4L) {
    cat("Retry with the interior point algorithm after",reticulate::py_to_r(fit$message),"\n")
    fit <- run("highs-ipm")
  }
  if (!reticulate::py_to_r(fit$success)) stop(reticulate::py_to_r(fit$message))
  x <- array_from_file(fit$x)
  residual <- c(-x,A%*%x,abs(sum(scale*x)-1))
  if (max(residual)>solver_tolerance) stop("Largest LP violation ",max(residual))
  x
}

# Introduce a final nonnegative variable that bounds all row violations.
# The historical direct yes/no test sometimes returned an unknown status.
feasible_weights <- function(A,scale) {
  n <- length(scale)
  result <- solve_linear(cbind(A,-1),c(rep(0,n),1),c(scale,0),maximize=FALSE)
  if (result[n+1L]>2e-8) return(NULL)
  result[seq_len(n)]
}

# For a log2 marker response in [lo,hi], write control weights first
# and then mutant weights, whose sum can absorb a common recovery factor.
fold_constraints <- function(profile,lo,hi) {
  upper <- array_from_file(np_lp$exp2(array(hi)))
  lower <- array_from_file(np_lp$exp2(array(lo)))
  rbind(cbind(-upper*profile,profile),cbind(lower*profile,-profile))
}
control_constraints <- function(classes,origin,fixed) {
  n <- length(classes)
  one <- rep(1,n)
  zero <- rep(0,n)
  earlier <- state_indicator(classes,"earlier")
  adult <- state_indicator(classes,"P63mat")
  rows <- switch(origin,
    free=matrix(numeric(),0L,2L*n),
    dominant=rbind(c(.70*one-adult,zero),c(earlier-.02*one,zero)),
    adult=rbind(c(earlier,zero)),
    pure=rbind(c(one-adult,zero)),
    half=rbind(c(.5*one-adult,zero)),
    stop("Unknown control restriction ",origin))
  if (fixed) rows <- rbind(rows,c(one,-one),c(-one,one))
  rows
}
marker_model <- function(d,classes,origin="free",fixed=FALSE,rule="marginal") {
  n <- length(classes)
  z <- rep(0,n)
  one <- rep(1,n)
  list(profile=as.matrix(d[,classes,drop=FALSE]),effect=d$effect,width=allowance(d,rule),
       restrictions=control_constraints(classes,origin,fixed),classes=classes,
       control=c(one,z),mutant=c(z,one),zero=z)
}
coefficients_at <- function(model,slack=0) {
  lo <- model$effect-model$width-slack
  hi <- model$effect+model$width+slack
  rbind(model$restrictions,fold_constraints(model$profile,lo,hi))
}
separate_mixtures <- function(x) {
  i <- seq_len(length(x)/2L)
  list(control=x[i]/sum(x[i]),mutant=x[-i]/sum(x[i]))
}
check_mixture <- function(model,x,slack=0) {
  parts <- separate_mixtures(x)
  y <- expected_fold(model$profile,parts$control,parts$mutant)
  difference <- abs(y-model$effect)-model$width-slack
  if (max(difference)>2e-5) {
    print(model$profile[which.max(difference),])
    stop("Log2 response outside the fitted interval by ",max(difference))
  }
  y
}

# Find the smallest common widening of the marker intervals in log2 units.
# Zero means there is an admissible mixture without extra error.
minimum_slack <- function(model) {
  attempt <- function(error) feasible_weights(coefficients_at(model,error),model$control)
  low <- 0
  high <- 0
  best <- attempt(0)
  if (is.null(best)) {
    high <- max(.25,max(abs(model$effect))+.01)
    best <- attempt(high)
    stopifnot(!is.null(best))
    while (high-low>1e-5) {
      mid <- (high+low)/2
      candidate <- attempt(mid)
      if (is.null(candidate)) low <- mid else {
        high <- mid
        best <- candidate
      }
    }
  }
  fitted <- check_mixture(model,best,high)
  list(error=high,weights=best,predicted=fitted)
}

# Separately match absolute mean signals with fixed or free total weight.
# The last variable supplies the constant 1 in the homogeneous inequalities.
absolute_levels <- function(d,classes,group,free_scale) {
  obs <- d[[group]]
  profile <- as.matrix(d[classes])
  n <- length(classes)
  attempt <- function(error) {
    upper <- reticulate::py_to_r(np_lp$exp2(error))
    lower <- reticulate::py_to_r(np_lp$exp2(-error))
    A <- rbind(cbind(profile,-obs*upper),cbind(-profile,obs*lower))
    if (!free_scale) A <- rbind(A,c(rep(1,n),-1),c(rep(-1,n),1))
    feasible_weights(A,c(rep(0,n),1))
  }
  low <- 0
  high <- 8
  best <- attempt(high)
  stopifnot(!is.null(best))
  while (high-low>1e-5) {
    mid <- (low+high)/2
    candidate <- attempt(mid)
    if (is.null(candidate)) low <- mid else {
      high <- mid
      best <- candidate
    }
  }
  weights <- best[seq_len(n)]
  prediction <- array_from_file(np_lp$matmul(profile,array(weights)))
  residuals <- array_from_file(np_lp$log2(array(prediction/obs)))
  stopifnot(max(abs(residuals-log2(as.vector(profile%*%weights)/obs)))<1e-12)
  stopifnot(max(abs(residuals))<=high+2e-5)
  list(error=high,weights=weights,residuals=residuals)
}
