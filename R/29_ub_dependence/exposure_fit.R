# 29_ub_dependence/exposure_fit.R
# A four-arm design keeps one row per candidate and one weight
# for the assigned group. At every step the other three weights
# for that row are exactly zero.
source("29_ub_dependence/site_definitions.R")
# Earlier primary analysis stopped at BFGS, before the
# additional moment refinement in 29_polycomb/cross_design.R.
first_fit <- function(x,group,common) {
  blocks <- balance_blocks(x,group,common,within_ub,within_k36)
  a <- blocks$matrix
  ids <- lapply(0:3,function(j)which(group==j))
  stopifnot(min(lengths(ids))>=10L)
  covariance <- matrix(0,ncol(a),ncol(a))
  for (i in ids) {
    v <- a[i,,drop=FALSE]
    z <- sweep(v,2L,colMeans(v),"-")
    covariance <- covariance+crossprod(z)/length(i)
  }
  eigenvectors <- eigen(covariance,symmetric=TRUE)
  keep <- rev(which(eigenvectors$values>max(1e-10,1e-10*max(eigenvectors$values))))
  transform <- sweep(eigenvectors$vectors[,keep,drop=FALSE],2L,sqrt(eigenvectors$values[keep]),"/")
  z <- a%*%transform
  dual <- entropy_moments(z,ids)
  fit <- optim(numeric(ncol(z)),function(theta)dual$evaluate(theta)$value,
               function(theta)dual$evaluate(theta)$gradient,method="BFGS",
               control=list(maxit=150L,reltol=1e-15))
  if (!is.finite(fit$value) || max(abs(fit$par))>1e4) NoSupport("Unbounded or nonfinite dual objective")
  solution <- dual$evaluate(fit$par)
  w <- solution$weight
  if (min(w)<=0) NoSupport("Weights at numerical boundary")
  weights <- vapply(0:3,function(j)w*(group==j),numeric(nrow(x)))
  before <- 1/lengths(ids)[group+1L]
  residuals <- blocks$names
  residuals$raw <- as.vector(crossprod(a,before))
  residuals$matched <- as.vector(crossprod(a,w))
  worst <- max(abs(residuals$matched))
  effective <- 1/colSums(weights^2)
  if (worst>1e-6) NoSupport("Original balance residual above 1e-6")
  if (min(effective)<10 || max(w)>.35) NoSupport("Concentrated fit")
  status <- list(n_terms=ncol(a),rank=ncol(z),iterations=unname(fit$counts["gradient"]),
       converged=fit$convergence==0L,status=fit$convergence,message="R BFGS",
       max_smd=worst,minimum_ess=min(effective),maximum_weight=max(w),dual_value=fit$value)
  list(weights=weights,status=status,constraints=residuals)
}
exposure_fit <- function(choice,method,first=FALSE) {
  x <- choice$data
  g <- choice$group
  if (method=="raw") return(balance(x,g))
  # Baseline matches control activity. The final fit also
  # balances observed acetylation response in two widths.
  terms <- if (method=="baseline") shared else c(shared,acetylation)
  if (first) return(first_fit(x,g,terms))
  balance(x,g,terms,within_ub,within_k36)
}
arm_support <- function(fit,choice) {
  n <- tabulate(choice$group+1L,4L)
  sizes <- 1/colSums(fit$weights^2)
  result <- as.data.table(fit$status)
  for (j in 0:3) result[,(paste0(c("n","ess"),j)):=list(n[j+1L],sizes[j+1L])]
  result
}
arm_moments <- function(fit,x,fields,flat=FALSE) {
  complete <- fields
  if (all(is.na(x$validation))) complete <- setdiff(complete,"validation")
  observed <- t(crossprod(fit$weights,as.matrix(x[,complete,with=FALSE])))
  stopifnot(all(is.finite(observed)))
  colnames(observed) <- four
  values <- cbind(variable=complete,as.data.table(observed))
  low <- observed[,2L]-observed[,1L]
  high <- observed[,4L]-observed[,3L]
  if (flat) {
    shift <- (observed[,4L]+observed[,3L]-observed[,2L]-observed[,1L])/2
    return(cbind(values,low=low,high=high,difference=high-low,response_shift=shift))
  }
  cbind(values,k_contrast_low=low,k_contrast_high=high,cross=high-low)
}
# Include unsupported assignments in the design record. A
# positive numerical probability always remains positive.
rotation_data <- function(choice,fit) {
  data.table(position=choice$positions,group=choice$group,
      mass=if (inherits(fit,"NoSupport")) NA_real_ else rowSums(fit$weights))
}

