# 29_polycomb/regularized_fit.R
# Use centered training predictors, population variance for scaling
# and a common penalty per training site. The calling section sets penalty.
ridge_fit <- function(train,response) {
  n <- nrow(train)
  center <- colMeans(train)
  centered <- sweep(train,2L,center,"-")
  variance <- colMeans(centered^2)
  eps <- .Machine$double.eps
  nearly_constant <- variance<=n*eps*variance+(n*center*eps)^2
  spread <- sqrt(variance)
  spread[nearly_constant] <- 1
  z <- sweep(centered,2L,spread,"/")
  target <- colMeans(response)
  y <- sweep(response,2L,target,"-")
  alpha <- penalty*n
  factor <- chol(crossprod(z)+diag(alpha,ncol(z)))
  slopes <- backsolve(factor,forwardsolve(t(factor),crossprod(z,y)))
  list(alpha=alpha,center=center,spread=spread,target=target,slopes=slopes)
}
ridge_forecast <- function(train,response,test) {
  fit <- ridge_fit(train,response)
  z <- sweep(sweep(test,2L,fit$center,"-"),2L,fit$spread,"/")
  sweep(z%*%fit$slopes,2L,fit$target,"+")
}

