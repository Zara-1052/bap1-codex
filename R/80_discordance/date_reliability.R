# 80_discordance/date_reliability.R
# Use the same linear projection for all dates and DNA responses.
# The residuals describe quantities left unexplained by the selected
# covariates. The projection includes a constant, even on local deviations.
remove_covariates <- function(z,predictors,early,adult,targets) {
  design <- cbind(intercept=1,as.matrix(z[predictors]))
  response <- as.matrix(z[c(early,adult,targets)])
  stopifnot(all(is.finite(design)),all(is.finite(response)))
  fit <- lm.fit(design,response,tol=1e-11)
  x <- fit$residuals
  list(early=x[,early,drop=FALSE],adult=x[,adult,drop=FALSE],dna=x[,targets,drop=FALSE],
       rank=fit$rank,columns=ncol(design),coefficients=fit$coefficients)
}

# Between-date products drop the diagonal. If date-specific errors
# are independent and uncorrelated with the shared signal, this
# estimates the shared component of the variance. Omissions use the
# same residuals, so do not recenter the reduced matrix.
date_component <- function(x) {
  q <- crossprod(x)/nrow(x)
  n <- ncol(q)
  stopifnot(n>=2L)
  single <- mean(diag(q))
  shared <- (sum(q)-sum(diag(q)))/(n*(n-1))
  average <- mean(q)
  list(measured=average,adjusted=shared,reliability_single=shared/single,
       reliability_mean=shared/average)
}

# Quantify the extra fraction of response variance explained by
# each age after conditioning on the other. Report incompatible
# covariance estimates explicitly instead of clipping them.
date_comparison <- function(early,adult,responses) {
  e <- date_component(early)
  a <- date_component(adult)
  first <- rowMeans(early)
  last <- rowMeans(adult)
  shared <- mean(first*last)
  N <- length(first)
  rows <- list()
  for (target in colnames(responses)) {
    y <- responses[,target]
    rhs <- c(sum(first*y),sum(last*y))/N
    vy <- sum(y^2)/N
    for (method in c("measured","adjusted")) {
      left <- e[[method]]
      right <- a[[method]]
      covariance <- matrix(c(left,shared,shared,right),nrow=2L)
      valid <- min(eigen(covariance,symmetric=TRUE,only.values=TRUE)$values)>0
      rho <- beta_e <- beta_a <- r2 <- increment_e <- increment_a <- NA_real_
      if (valid) {
        beta <- solve(covariance,rhs)
        rho <- shared/sqrt(left*right)
        beta_e <- beta[1]*sqrt(left)
        beta_a <- beta[2]*sqrt(right)
        r2 <- sum(rhs*beta)/vy
        increment_e <- r2-rhs[2]^2/right/vy
        increment_a <- r2-rhs[1]^2/left/vy
        valid <- r2<=1+1e-6
      }
      rows[[paste(target,method)]] <- data.frame(target,method,n=N,
        early_rel_1=e$reliability_single,adult_rel_1=a$reliability_single,
        early_rel_mean=e$reliability_mean,adult_rel_mean=a$reliability_mean,valid,
        early_var=left,adult_var=right,shared,age_r=rho,early_sd=beta_e,adult_sd=beta_a,r2,
        early_add=increment_e,adult_add=increment_a,extra_adult=increment_a-increment_e)
    }
  }
  dplyr::bind_rows(rows)
}
