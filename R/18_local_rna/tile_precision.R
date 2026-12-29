# 18_local_rna/tile_precision.R
# Restore the original reduction and L-BFGS-B arithmetic for 18m.
# The direct R loss, gradient and optimizer are in overlap_weights.R.
# From research/R in mariner_env run   Rscript 18_local_rna/section_18m_tile_balance.R

source("shared/formats.R")
# Use the original elementary log and mean reductions on arrays of
# local covariates. Distances enter as integers, promoted to doubles.
source_log1p <- function(x) {
  np <- reticulate::import("numpy",convert = FALSE)
  if (is.data.frame(x)) return(as.data.frame(lapply(x,source_log1p)))
  as.numeric(array_from_file(np$log1p(as.numeric(x))))
}
source_rowmean <- function(x) {
  np <- reticulate::import("numpy",convert = FALSE)
  array_from_file(np$mean(np$asfortranarray(x),axis = 1L))
}

# Standardize the fitted population, dividing by n. A two-pass variance
# includes the residual-sum correction and leaves constant columns at zero.
source_standardize <- function(features) {
  np <- reticulate::import("numpy",convert = FALSE)
  x <- as.matrix(features)
  storage.mode(x) <- "double"
  n <- nrow(x)
  sums <- function(m) array_from_file(np$sum(np$asfortranarray(m),axis = 0L))
  center <- sums(x)/n
  z <- sweep(x,2,center,"-")
  variance <- (sums(z^2)-sums(z)^2/n)/n
  spread <- sqrt(variance)
  eps <- .Machine$double.eps
  constant <- variance <= n*eps*variance+(n*center*eps)^2
  spread[constant] <- 1
  list(x = sweep(z,2,spread,"/"),center = center,spread = spread)
}

# In a small nearly separated stratum, a different optimizer implementation
# perturbed several estimates. Match the source's scalar loss primitive and
# numerical line search while building the logistic objective in R.
# eta = X beta + intercept, loss = log(1+exp(eta)) − y eta,
# derivative = logistic(eta) − y. Check both formulas at the fitted solution.
source_overlap_fit <- function(features,target,C = 10,max_iter = 500L) {
  np <- reticulate::import("numpy",convert = FALSE)
  solver <- reticulate::import("scipy.optimize",convert = FALSE)
  pointwise <- reticulate::import("sklearn._loss.loss",convert = FALSE)$HalfBinomialLoss()
  data <- source_standardize(features)
  z <- data$x
  x <- np$ascontiguousarray(z)
  y <- np$ascontiguousarray(as.numeric(target))
  n <- nrow(z)
  p <- ncol(z)
  lambda <- 1/(C*n)
  stopifnot(all(is.finite(z)),length(target) == n,any(target),any(!target))
  slopes <- reticulate::import_builtins(convert = FALSE)$slice(0L,p)
  objective <- function(coef) {
    beta <- coef[slopes]
    prediction <- np$add(np$matmul(x,beta),coef[p])
    terms <- pointwise$loss_gradient(y,prediction,n_threads = 1L)
    average <- np$divide(np$sum(terms[[0L]]),n)
    penalty <- np$multiply(lambda/2,np$dot(beta,beta))
    residual <- np$divide(terms[[1L]],n)
    derivative <- np$add(np$matmul(x$T,residual),np$multiply(lambda,beta))
    gradient <- np$append(derivative,np$sum(residual))
    reticulate::tuple(np$add(average,penalty),gradient)
  }
  fit <- solver$minimize(objective,np$zeros(p+1L),method = "L-BFGS-B",jac = TRUE,
             options = reticulate::dict(maxiter = max_iter,maxls = 50L,gtol = 1e-4,ftol = 64*.Machine$double.eps))
  if (!reticulate::py_to_r(fit$success)) stop(reticulate::py_to_r(fit$message))
  beta <- setNames(array_from_file(fit$x),c(colnames(z),"intercept"))
  eta <- drop(z %*% beta[1:p])+beta[p+1L]
  probability <- plogis(eta)
  weight <- ifelse(target,1-probability,probability)
  loss <- mean(pmax(eta,0)+log1p(exp(-abs(eta)))-target*eta)+lambda*sum(beta[1:p]^2)/2
  residual <- (probability-target)/n
  gradient <- c(drop(crossprod(z,residual))+lambda*beta[1:p],sum(residual))
  stopifnot(abs(loss-reticulate::py_to_r(fit$fun)) < 1e-12,
            max(abs(gradient-array_from_file(fit$jac))) < 1e-12)
  list(weight = weight,probability = probability,standardized = z,center = data$center,spread = data$spread,
       coefficient = beta,objective = loss,max_gradient = max(abs(gradient)))
}
