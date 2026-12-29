# 18_local_rna/overlap_weights.R
# Contrast two chromatin classes after weighting both toward shared support.
# From research/R run   Rscript 18_local_rna/section_18i_summit_balance.R

# Keep all observed categories, including a one-category stratum. Its
# standardized indicator becomes zero on centering. Preserve label order.
context_indicators <- function(labels) {
  levels <- sort(unique(labels),method = "radix")
  matrix <- vapply(levels,function(value) as.numeric(labels == value),numeric(length(labels)))
  colnames(matrix) <- paste0("context_",levels)
  as.data.frame(matrix)
}

# Use only the *other six controls* when predicting local baseline RNA for
# the held-out pair. Return each normalized arithmetic mean before log1p.
training_rna <- function(values,idx,scale,keys,pair,average = rowMeans) {
  train <- ctrl_col[-pair]
  baseline <- lapply(keys,function(name) {
    average(scaled(values[[name]][idx,train,drop = FALSE],scale[train]))
  })
  as.data.frame(setNames(baseline,keys))
}

# Minimize the average binomial negative log-likelihood with an L2 penalty
# of 1/(2*C*n) on slopes. The intercept is free. Use population SD before
# fitting and keep centers, scales and coefficients to inspect any one fit.
overlap_fit <- function(features,target,C = 10,max_iter = 500L) {
  x <- as.matrix(features)
  storage.mode(x) <- "double"
  stopifnot(all(is.finite(x)),length(target) == nrow(x),any(target),any(!target))
  center <- colMeans(x)
  z <- sweep(x,2,center,"-")
  spread <- sqrt(colMeans(z^2))
  spread[spread == 0] <- 1
  z <- sweep(z,2,spread,"/")
  n <- nrow(z)
  p <- ncol(z)
  lambda <- 1/(C*n)
  negative_log_likelihood <- function(beta) {
    score <- drop(z %*% beta[1:p])+beta[p+1L]
    loss <- pmax(score,0)+log1p(exp(-abs(score)))-target*score
    mean(loss)+lambda*sum(beta[1:p]^2)/2
  }
  gradient <- function(beta) {
    score <- drop(z %*% beta[1:p])+beta[p+1L]
    residual <- (plogis(score)-target)/n
    c(drop(crossprod(z,residual))+lambda*beta[1:p],sum(residual))
  }
  initial <- setNames(numeric(p+1L),c(colnames(z),"intercept"))
  fit <- optim(initial,negative_log_likelihood,gradient,method = "L-BFGS-B",
               control = list(maxit = max_iter,lmm = 10L,pgtol = 1e-4,factr = 64))
  if (fit$convergence != 0) stop(fit$message)
  beta <- fit$par
  probability <- plogis(drop(z %*% beta[1:p])+beta[p+1L])
  weight <- ifelse(target,1-probability,probability)
  stopifnot(all(is.finite(weight)))
  list(weight = weight,probability = probability,standardized = z,center = center,spread = spread,
       coefficient = beta,objective = fit$value,max_gradient = max(abs(gradient(beta))))
}

# The standardized training covariates and held-out responses have different
# scales. Compare within-group weighted means, normalizing each side to one.
balance_statistics <- function(x,target,w) {
  x <- as.matrix(x)
  stopifnot(nrow(x) == length(w),length(target) == length(w))
  a <- x[target, ,drop = FALSE]
  b <- x[!target, ,drop = FALSE]
  data.frame(covariate = colnames(x),before = colMeans(a)-colMeans(b),
             after = weighted_libraries(a,w[target])-weighted_libraries(b,w[!target]),row.names = NULL)
}

# Store each standardized slope and the intercept with the fitted loss.
fit_parameters <- function(fit) {
  data.frame(term = names(fit$coefficient),coefficient = as.numeric(fit$coefficient),center = c(fit$center,NA),
             scale = c(fit$spread,NA),negative_log_likelihood = fit$objective,
             maximum_gradient = fit$max_gradient,row.names = NULL)
}
