# 80_discordance/native_ridge/regional_ridge.R
# Refit each nested model separately on the same training chromosomes.
# The training cross-products are shared across models in a given fold.
source("80_discordance/regional_predictions.R")

# Standardizing columns before ridge and using alpha = .02 * n
# is equivalent to penalizing each original-scale coefficient by
# .02 times the training sum of squared deviations of that variable.
ridge_chromosome <- function(x,y,models,held,alpha=.02,minimum=1e-8) {
  train <- x[!held, ,drop=FALSE]
  response <- y[!held, ,drop=FALSE]
  xm <- colMeans(train)
  ym <- colMeans(response)
  design <- sweep(train,2,xm,"-")
  gram <- crossprod(design)
  cross <- crossprod(design,sweep(response,2,ym,"-"))
  penalized <- gram+diag(alpha*diag(gram))
  use <- diag(gram)>minimum
  coefficients <- lapply(models,function(columns) {
    idx <- match(columns,colnames(x))
    kept <- idx[use[idx]]
    stopifnot(!anyNA(idx),length(kept)>0L)
    solve(penalized[kept,kept,drop=FALSE],cross[kept, ,drop=FALSE])
  })
  list(xm=xm,ym=ym,n=nrow(train),squared_norm=diag(gram),coefficients=coefficients)
}

# The coefficients already refer to the unscaled predictors.
# Restore the training mean, never the held chromosome mean.
predict_centers <- function(x,parameters) {
  centered <- sweep(x,2,parameters$xm,"-")
  lapply(parameters$coefficients,function(beta) {
    estimate <- centered[,rownames(beta),drop=FALSE] %*% beta
    sweep(estimate,2,parameters$ym,"+")
  })
}
# Verify the chr1 fit with the alternative standardized equation.
# Return the largest difference from the unscaled predictions.
compare_scaling <- function(x,y,held,fit,predicted,key,alpha) {
  variables <- rownames(fit$coefficients[[key]])
  scale <- sqrt(fit$squared_norm[variables]/fit$n)
  all <- sweep(sweep(x[,variables,drop=FALSE],2,fit$xm[variables],"-"),2,scale,"/")
  x0 <- all[!held, ,drop=FALSE]
  y0 <- sweep(y[!held, ,drop=FALSE],2,fit$ym,"-")
  upper <- chol(crossprod(x0)+diag(alpha*fit$n,ncol(x0)))
  beta <- backsolve(upper,forwardsolve(t(upper),crossprod(x0,y0)))
  estimate <- sweep(all[held, ,drop=FALSE] %*% beta,2,fit$ym,"+")
  max(abs(estimate-predicted[[key]]))
}
