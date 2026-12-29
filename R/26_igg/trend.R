# 26_igg/trend.R
# Reproduce the truncated-cubic density adjustment in the megabase
# check. One additive set of terms is built for each predictor.
background_trend <- function(x,y) {
  x <- as.matrix(x)
  stopifnot(nrow(x)==length(y),all(is.finite(x)),all(is.finite(y)))
  knots <- apply(x,2L,quantile,probs=(1:7)/8,names=FALSE,type=7L)
  design <- matrix(1,nrow=nrow(x),ncol=1L)
  for (i in seq_len(ncol(x))) {
    value <- x[,i]
    basis <- vapply(knots[,i],function(cutoff)pmax(value-cutoff,0)^3,numeric(length(y)))
    design <- cbind(design,value,basis)
  }
  fit <- lm.fit(design,y,tol=max(dim(design))*.Machine$double.eps)
  if (fit$rank!=ncol(design)) stop("Inspect rank-deficient spline")
  list(x=x,y=y,knots=knots,design=design,coefficients=fit$coefficients,
       predicted=fit$fitted.values,residuals=fit$residuals,r2=1-var(fit$residuals)/var(y))
}
