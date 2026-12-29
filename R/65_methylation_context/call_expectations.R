# 65_methylation_context/call_expectations.R
# A pooled context model estimates how often a tested row with the
# measured information and baseline would be called in this dataset.
source("65_methylation_context/information.R")
information_decile <- function(logN,zero_based=FALSE) {
  limits <- quantile(logN,probs=0:10/10,type=7,names=FALSE)
  stopifnot(all(diff(limits)>0))
  # qcut assigns a tie at the boundary to the interval on the left.
  bin <- cut(logN,breaks=limits,labels=FALSE,include.lowest=TRUE,right=TRUE)
  list(id=bin-as.integer(zero_based),limits=limits)
}
# Cubic B-spline with five columns after removing the first basis.
# Interior knots are the two tertiles of the pooled measurements.
context_design <- function(logN,control=NULL) {
  x <- cbind(intercept=1,splines::bs(logN,df=5))
  if (!is.null(control)) x <- cbind(x,splines::bs(control,df=5))
  colnames(x) <- c("intercept",paste0("coverage",1:5),
                   if(!is.null(control)) paste0("baseline",1:5))
  x
}
expected_calls <- function(logN,call,control=NULL) {
  design <- context_design(logN,control)
  fit <- glm.fit(design,call,family=binomial(),control=glm.control(epsilon=1e-14,maxit=50L))
  stopifnot(fit$converged,fit$rank==ncol(design),all(is.finite(fit$coefficients)))
  list(beta=fit$coefficients,rank=fit$rank,iterations=fit$iter,probability=fit$fitted.values)
}
