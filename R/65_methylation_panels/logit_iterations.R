# 65_methylation_panels/logit_iterations.R
# A binary response with the marked state as the coefficient of
# interest. Use cubic, intercept-free splines with pooled quantile
# knots. The 6-column basis has three inner knots, the 4-column one
# has one. The first two columns always have the same interpretation.
state_design <- function(pc,adjust=NULL,df=6L) {
  x <- cbind(intercept=1,polycomb=as.numeric(pc))
  if (!is.null(adjust)) {
    basis <- splines::bs(adjust,df=df,degree=3L,intercept=FALSE)
    colnames(basis) <- paste0("spline_",seq_len(ncol(basis)))
    x <- cbind(x,basis)
  }
  x
}

# The historical likelihood optimizer normalized the negative log
# likelihood Hessian and score by n, then added 1e-10 on the diagonal
# for the step only. The final covariance uses the unmodified Hessian.
# Retain the complete path to diagnose fits reaching their limit.
logit_attempt <- function(design,y,limit,precision=1e-8,ridge=1e-10) {
  x <- design
  n <- nrow(x)
  stopifnot(n==length(y),all(y %in% c(0,1)),all(is.finite(x)))
  beta <- rep(0,ncol(x))
  path <- matrix(0,limit,ncol(x),dimnames=list(NULL,colnames(x)))
  for (i in seq_len(limit)) {
    fitted <- 1/(1+exp(-drop(x %*% beta)))
    gradient <- drop(crossprod(x,fitted-y))/n
    hessian <- crossprod(x*fitted*(1-fitted),x)/n
    diag(hessian) <- diag(hessian)+ridge
    update <- solve(hessian,gradient,tol=0)
    beta <- beta-update
    path[i,] <- beta
    if (max(abs(update))<=precision) break
  }
  fitted <- 1/(1+exp(-drop(x %*% beta)))
  hessian <- crossprod(x*fitted*(1-fitted),x)/n
  covariance <- solve(hessian,tol=0)/n
  se <- sqrt(diag(covariance))
  ci <- cbind(beta-qnorm(.975)*se,beta+qnorm(.975)*se)
  list(coef=beta,CI=ci,iter=c(i,as.integer(i<limit)),fitted=fitted,
       path=path[seq_len(i),,drop=FALSE],last_step=max(abs(update)),condition=kappa(hessian,exact=TRUE))
}
