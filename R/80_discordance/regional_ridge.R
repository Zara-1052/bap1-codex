# 80_discordance/regional_ridge.R
# Refit each nested model separately on the same training chromosomes.
# The training cross-products are shared across models in a given fold.
source("80_discordance/regional_predictions.R")

# Standardizing columns before ridge and using alpha = .02 * n
# is equivalent to penalizing each original-scale coefficient by
# .02 times the training sum of squared deviations of that variable.
ridge_chromosome <- function(x,y,models,held,alpha=.02,minimum=1e-8) {
  train <- x[!held, ,drop=FALSE]
  response <- y[!held, ,drop=FALSE]
  # For the released comparison use row-major reductions on the
  # actual training rows. Retain the ordinary R fit as a diagnostic.
  # All centering, feature choices, penalty and exclusions stay fixed.
  order <- Sys.getenv("BAP1_RIDGE_ARITHMETIC","source")
  stopifnot(order %in% c("source","R"))
  if (order=="source") {
    np <- reticulate::import("numpy",convert=FALSE)
    average <- function(m) setNames(array_from_file(np$mean(np$ascontiguousarray(m),axis=0L)),colnames(m))
  } else average <- colMeans
  xm <- average(train)
  ym <- average(response)
  design <- sweep(train,2,xm,"-")
  residual <- sweep(response,2,ym,"-")
  if (order=="source") {
    a <- np$ascontiguousarray(design)
    gram <- array_from_file(np$matmul(a$T,a))
    cross <- array_from_file(np$matmul(a$T,np$ascontiguousarray(residual)))
    dimnames(gram) <- list(names(xm),names(xm))
    dimnames(cross) <- list(names(xm),names(ym))
  } else {
    gram <- crossprod(design)
    cross <- crossprod(design,residual)
  }
  penalized <- gram+diag(alpha*diag(gram))
  use <- diag(gram)>minimum
  coefficients <- lapply(models,function(columns) {
    idx <- match(columns,colnames(x))
    kept <- idx[use[idx]]
    stopifnot(!anyNA(idx),length(kept)>0L)
    matrix <- penalized[kept,kept,drop=FALSE]
    rhs <- cross[kept, ,drop=FALSE]
    if (order=="R") return(solve(matrix,rhs))
    beta <- array_from_file(np$linalg$solve(np$ascontiguousarray(matrix),np$ascontiguousarray(rhs)))
    dimnames(beta) <- dimnames(rhs)
    beta
  })
  list(order=order,xm=xm,ym=ym,n=nrow(train),squared_norm=diag(gram),coefficients=coefficients)
}

# The coefficients already refer to the unscaled predictors.
# Restore the training mean, never the held chromosome mean.
predict_centers <- function(x,parameters) {
  centered <- sweep(x,2,parameters$xm,"-")
  lapply(parameters$coefficients,function(beta) {
    held <- centered[,rownames(beta),drop=FALSE]
    if (identical(parameters$order,"source")) {
      np <- reticulate::import("numpy",convert=FALSE)
      estimate <- array_from_file(np$matmul(np$asfortranarray(held),np$ascontiguousarray(beta)))
      dimnames(estimate) <- list(rownames(held),colnames(beta))
    } else estimate <- held %*% beta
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
