# 84_spatial_recount/newton_balance.R
# Estimate separate unit-mass weights for each response group. Require
# the coefficients for a given feature to sum to zero across groups.
# A Helmert basis enforces this without singling out a reference group.
helmert_rows <- function(groups) {
  h <- -t(stats::contr.helmert(groups))
  h/sqrt(rowSums(h^2))
}
# Evaluate the sum of the group log normalizers and the squared penalty.
# The gradient uses the tilted feature means. Each arm contributes its
# weighted covariance to the Hessian in the common contrast coordinates.
tilted_loss <- function(z,x,indices,H,ridge,curvature=TRUE) {
  beta <- crossprod(H,z)
  value <- .5*ridge*sum(z^2)
  if (curvature) {
    hessian <- diag(ridge,length(z))
    w <- numeric(nrow(x))
    means <- matrix(0,ncol(H),ncol(x))
  }
  for (j in seq_along(indices)) {
    ix <- indices[[j]]
    arm <- x[ix,,drop=FALSE]
    score <- drop(arm %*% beta[j, ])
    maximum <- max(score)
    mass <- exp(score-maximum)
    value <- value+(maximum+log(sum(mass)))
    if (!curvature) next
    w[ix] <- mass/sum(mass)
    means[j, ] <- drop(crossprod(w[ix],arm))
    deviation <- sweep(arm,2L,means[j, ])
    covariance <- crossprod(deviation*w[ix],deviation)
    hessian <- hessian+kronecker(tcrossprod(H[,j]),covariance)
  }
  if (!curvature) return(value)
  list(loss=value,gradient=H %*% means+ridge*z,hessian=hessian,weight=w,means=means)
}
# Select all arms simultaneously, standardizing over their joint
# sample with the population SD. A constant column is centered only.
newton_balance <- function(data,group,arms,ridge=.003) {
  ix <- setNames(lapply(arms,function(label) which(group==label)),arms)
  raw <- as.matrix(data)
  if (any(!is.finite(raw))) {
    bad <- which(!is.finite(raw),arr.ind=TRUE)[1, ]
    stop("Missing feature ",names(data)[bad[2]]," in row ",bad[1])
  }
  stopifnot(nrow(raw)==length(group),all(group %in% arms),all(lengths(ix)>0))
  x <- sweep(raw,2L,colMeans(raw))
  spread <- sqrt(colMeans(x^2))
  x <- sweep(x,2L,ifelse(spread<1e-7,1,spread),"/")
  H <- helmert_rows(length(arms))
  z <- matrix(0,nrow(H),ncol(x))
  path <- list()
  for (i in seq_len(80L)) {
    fit <- tilted_loss(z,x,ix,H,ridge)
    error <- max(abs(fit$gradient))
    path[[i]] <- data.frame(iteration=i-1L,loss=fit$loss,gradient=error,fraction=NA_real_)
    if (error<1e-7) break
    # Solve the positive-definite system by Cholesky decomposition.
    # Backtrack until the loss drops by at least 1% of the linear prediction.
    factor <- chol(fit$hessian)
    u <- forwardsolve(t(factor),as.vector(t(fit$gradient)))
    step <- matrix(backsolve(factor,u),nrow(H),byrow=TRUE)
    predicted <- sum(fit$gradient*step)
    fraction <- 1
    while (tilted_loss(z-fraction*step,x,ix,H,ridge,FALSE)>fit$loss-.01*fraction*predicted) {
      fraction <- fraction*.5
      if (fraction<=1e-9) stop("Backtracking failed at iteration ",i)
    }
    z <- z-fraction*step
    path[[i]]$fraction <- fraction
  }
  if (error>=1e-7) stop("Unresolved gradient ",error)
  stopifnot(max(abs(rowsum(fit$weight,group)-1))<1e-8)
  list(w=fit$weight,path=do.call(rbind,path),spread=spread,coefficient=crossprod(H,z),
       means=fit$means,error=error)
}
