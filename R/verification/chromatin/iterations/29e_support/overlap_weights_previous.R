# 29_polycomb/overlap_weights.R
# Overlap weights compare two groups where the measured covariates
# support both. Each arm has total weight one. A failed fit supplies
# no estimate. Use tryCatch(..., BalanceFailure=...) to retain its reason.
balance_failure <- function(reason) {
  stop(structure(list(message=reason,call=NULL),class=c("BalanceFailure","error","condition")))
}

overlap_weights <- function(high,design) {
  stopifnot(!anyNA(high),all(high %in% 0:1),nrow(design)==length(high))
  high <- as.logical(high)
  if(!any(high) || all(high)) balance_failure("near-zero common support")
  if (!ncol(design)) return(list(high=high/sum(high),low=(!high)/sum(!high),
        balance=data.frame(feature=character(),unweighted_smd=numeric(),weighted_smd=numeric()),
        kept=character(),iterations=0L,probability=rep(mean(high),length(high))))

  # Standardize with the population SD, excluding constants only from
  # the regression. Keep every initial column for the balance audit.
  x <- as.matrix(design)
  storage.mode(x) <- "double"
  if (any(!is.finite(x))) {
    i <- which(!is.finite(x),arr.ind=TRUE)[1L,]
    stop("Missing ",colnames(x)[i[2L]]," at selected row ",i[1L])
  }
  z <- sweep(x,2L,colMeans(x),"-")
  denominator <- sqrt(colMeans(z^2))
  denominator[denominator==0] <- 1
  z <- sweep(z,2L,denominator,"/")
  qr_fit <- qr(z,LAPACK=TRUE)
  retained <- sum(abs(diag(qr.R(qr_fit)))>1e-8)
  columns <- qr_fit$pivot[seq_len(retained)]
  formula <- cbind(intercept=1,z[,columns,drop=FALSE])
  fit <- glm.fit(formula,as.numeric(high),family=binomial("logit"),
                 control=glm.control(maxit=120L,epsilon=1e-14))
  if (!fit$converged) balance_failure("logistic fit did not converge")
  beta <- fit$coefficients
  beta[is.na(beta)] <- 0
  p <- plogis(as.vector(formula%*%beta))
  if (all(abs(p-high)<=1e-8+1e-5*as.numeric(high)))
    balance_failure("Perfect separation or prediction detected, parameter may not be identified")
  # The upper group receives the estimated probability of belonging
  # to the lower group. The reciprocal rule applies to the lower group.
  upper <- high*(1-p)
  lower <- (!high)*p
  if (min(sum(upper),sum(lower))<1e-7) balance_failure("near-zero common support")
  upper <- upper/sum(upper)
  lower <- lower/sum(lower)
  check <- data.frame(feature=colnames(x),
    unweighted_smd=colMeans(z[high,,drop=FALSE])-colMeans(z[!high,,drop=FALSE]),
    weighted_smd=as.vector(crossprod(upper-lower,z)),row.names=NULL)
  worst <- max(abs(check$weighted_smd))
  if (!is.finite(worst) || worst>=1e-5) balance_failure(sprintf("weighted standardized difference %.15g",worst))
  list(high=upper,low=lower,balance=check,kept=colnames(x)[columns],
       iterations=fit$iter,probability=p)
}
