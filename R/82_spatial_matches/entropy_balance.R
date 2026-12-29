# 82_spatial_matches/entropy_balance.R
# Each response group starts with uniform weights. Penalize a departure
# from uniformity by relative entropy and a difference from the pooled
# target by squared distance between standardized feature means.
source("shared/formats.R")

# Work with the original double-precision matrix reductions. The
# choice of optimizer, ridge, stopping rules, design and group
# membership all remain visible here in R.
balance_arms <- function(x,group,ridge=.003,column_major=TRUE) {
  np <- reticulate::import("numpy",convert=FALSE)
  optimizer <- reticulate::import("scipy.optimize",convert=FALSE)
  labels <- sort(unique(group),method="radix")
  by_arm <- lapply(labels,function(v) which(group==v))
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  stopifnot(nrow(x)==length(group),all(is.finite(x)),!anyNA(group),ridge>0)
  # Use the population SD over the selected regions. A nearly constant
  # term is centered and retained, but it is not divided by a tiny SD.
  raw <- if (column_major) np$asfortranarray(x) else np$ascontiguousarray(x)
  center <- array_from_file(np$mean(raw,axis=0L))
  sd <- array_from_file(np$std(raw,axis=0L))
  standardized <- sweep(sweep(x,2L,center),2L,ifelse(sd>1e-7,sd,1),"/")
  parts <- lapply(by_arm,function(i) np$ascontiguousarray(standardized[i, ,drop=FALSE]))
  n <- lengths(by_arm)
  k <- length(labels)
  shape <- reticulate::tuple(k,ncol(x))

  # Center each feature's coefficients across the groups. The derivative
  # of the log mean exponential is the weighted feature mean. Subtract
  # the average over groups to target the same mean in all arms.
  times <- np$multiply
  dot <- np$matmul
  minus <- np$subtract
  plus <- np$add
  divide <- np$divide
  maximum <- np$max
  total <- np$sum
  exponential <- np$exp
  logarithm <- np$log
  reshape <- np$reshape
  stack <- np$stack
  flatten <- np$ravel
  average <- np$mean
  centered <- function(b) minus(b,average(b,axis=0L))
  objective <- function(theta) {
    b <- centered(reshape(theta,shape))
    means <- vector("list",k)
    loss <- 0
    for (j in seq_len(k)) {
      score <- dot(parts[[j]],b[[j-1L]])
      largest <- maximum(score)
      mass <- exponential(minus(score,largest))
      denominator <- total(mass)
      w <- divide(mass,denominator)
      means[[j]] <- dot(w,parts[[j]])
      loss <- plus(loss,plus(largest,logarithm(divide(denominator,n[j]))))
    }
    gradient <- plus(flatten(centered(stack(means))),times(ridge,theta))
    value <- plus(loss,times(ridge*.5,dot(theta,theta)))
    reticulate::tuple(value,gradient)
  }
  fit <- optimizer$minimize(objective,np$zeros(k*ncol(x)),method="L-BFGS-B",jac=TRUE,
          options=reticulate::dict(maxiter=1500L,ftol=1e-12,gtol=1e-7,maxcor=25L))
  error <- max(abs(array_from_file(fit$jac)))
  if (!isTRUE(reticulate::py_to_r(fit$success)) || error>1e-4)
    stop(reticulate::py_to_r(fit$message)," maximum gradient ",error)

  # Reconstruct each unit-mass vector. Check both the optimizer's
  # solution and an ordinary R calculation of its weighted means.
  coefficients <- centered(reshape(fit$x,shape))
  beta <- array_from_file(coefficients)
  weights <- numeric(nrow(x))
  means <- matrix(NA_real_,k,ncol(x),dimnames=list(labels,colnames(x)))
  for (j in seq_len(k)) {
    i <- by_arm[[j]]
    score <- dot(parts[[j]],coefficients[[j-1L]])
    mass <- exponential(minus(score,maximum(score)))
    weights[i] <- array_from_file(divide(mass,total(mass)))
    means[j, ] <- array_from_file(dot(np$array(weights[i]),parts[[j]]))
    v <- colSums(standardized[i, ,drop=FALSE]*weights[i])
    stopifnot(abs(sum(weights[i])-1)<1e-7,min(weights[i])>=0,max(abs(v-means[j, ]))<1e-10)
  }
  gradient <- sweep(means,2L,colMeans(means))+ridge*beta
  stopifnot(max(abs(gradient))<=1e-4)
  gap <- apply(means,2L,function(v) max(v)-min(v))
  list(weight=weights,gap=gap,iterations=as.integer(reticulate::py_to_r(fit$nit)),
       gradient=error,means=means,standardized=standardized,coefficient=beta)
}
