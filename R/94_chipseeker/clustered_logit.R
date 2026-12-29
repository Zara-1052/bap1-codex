# 94_chipseeker/clustered_logit.R
# Model feature presence at the measured peak. Compare gains or losses
# with the other tests, with or without a quadratic in full log10 width.
# The original design and Newton step use NumPy's binary64 operations.
# Retain the same reduction order for the nearly collinear width terms.
source("shared/formats.R")
np <- reticulate::import("numpy",convert=FALSE)
matrix_product <- function(a,b) array_from_file(np$dot(a,b))
feature_odds <- function(d,y,adjust=TRUE) {
  stopifnot(is.logical(y),length(y)==nrow(d),!anyNA(y),all(d$peak_width>0))
  design <- cbind(intercept=1,up=as.numeric(d$cls=="up"),down=as.numeric(d$cls=="down"))
  if (adjust) {
    lw <- array_from_file(np$log10(as.numeric(d$peak_width)))
    design <- cbind(design,lw,lw2=lw^2)
  }
  x <- np$ascontiguousarray(design,dtype="float64")
  response <- as.numeric(y)
  n <- nrow(design)
  # Minimize negative log likelihood per peak. Only the Newton step
  # uses the 1e−10 diagonal term. The estimate's information matrix
  # uses the unmodified binomial variance.
  probability <- function(coefficients) {
    eta <- matrix_product(x,coefficients)
    1/(1+array_from_file(np$exp(-eta)))
  }
  information <- function(p) {
    weighted <- np$multiply(p*(1-p),np$transpose(x))
    matrix_product(weighted,x)
  }
  beta <- numeric(ncol(design))
  path <- list()
  for (i in 1:35) {
    p <- probability(beta)
    gradient <- -matrix_product(response-p,x)/n
    hessian <- information(p)/n
    diag(hessian) <- diag(hessian)+1e-10
    step <- array_from_file(np$linalg$solve(hessian,gradient))
    old <- beta
    beta <- beta-step
    path[[i]] <- beta
    if (max(abs(beta-old))<=1e-8) break
  }
  converged <- i<35L
  if (!converged) {print(tail(do.call(rbind,path)));stop("Unresolved binomial fit")}
  p <- probability(beta)
  names(beta) <- colnames(design)

  # Sum score contributions within a chromosome before taking the
  # outer products. Preserve the first-observed cluster order.
  chromosome <- match(d$chr,unique(d$chr))-1L
  scores <- rowsum(design*(response-p),chromosome,reorder=FALSE)
  inverse <- array_from_file(np$linalg$inv(information(p)))
  g <- nrow(scores)
  correction <- g/(g-1)*((n-1)/(n-ncol(design)))
  covariance <- correction*matrix_product(matrix_product(inverse,crossprod(scores)),t(inverse))
  dimnames(covariance) <- list(colnames(design),colnames(design))
  list(uid=d$uid,x=design,y=response,chrom=chromosome,beta=beta,probability=p,
       clusters=unique(d$chr),scores=scores,correction=correction,covariance=covariance,
       converged=converged,iterations=i,steps=do.call(rbind,path))
}
