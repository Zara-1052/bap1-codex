# shared/overlap_fit.R
# Compare two groups at common support. Every row is a locus. The
# unstandardized columns and binary membership are defined by the study.
# SciPy supplies the numerical optimizer used in the original fits.
# R defines the objective, gradient, curvature, scaling and all weights.
source("shared/formats.R")
Sys.setenv(JOBLIB_MULTIPROCESSING="0")

fit_overlap <- function(covariates,case,limited_memory=FALSE) {
  x <- as.matrix(covariates)
  storage.mode(x) <- "double"
  control <- !case
  stopifnot(is.logical(case),all(is.finite(x)),nrow(x)==length(case),
            any(case),any(control),!anyNA(case))
  if (!ncol(x)) return(list(a=case/sum(case),b=control/sum(control),
     diagnostics=data.frame(status="unweighted",error=NA_real_,n_cov=0L,
       optimizer_ok=NA,gradient=NA_real_,mass=NA_real_)))
  # Center at the pooled mean and scale by population SD. Drop constants
  # separately for each comparison, including chromosome omissions.
  np <- reticulate::import("numpy",convert=FALSE)
  scipy <- reticulate::import("scipy.optimize",convert=FALSE)
  special <- reticulate::import("scipy.special",convert=FALSE)
  columns <- np$asfortranarray(x)
  spread <- array_from_file(np$std(columns,axis=0L))
  kept <- which(spread>1e-10)
  x <- x[,kept,drop=FALSE]
  columns <- np$asfortranarray(x)
  center <- array_from_file(np$mean(columns,axis=0L))
  z <- cbind(intercept=1,sweep(sweep(x,2,center),2,spread[kept],"/"))
  design <- np$asfortranarray(z)
  target <- np$array(as.numeric(case))
  flags <- np$array(case)
  penalty <- np$diag(np$array(c(0,rep(2e-5,length(kept)))))
  initial <- c(as.numeric(reticulate::py_to_r(np$log(sum(case)/sum(control)))),rep(0,length(kept)))

  # Negative log likelihood for a binary response plus 1e-5 times the sum of squared
  # slopes. Leave the intercept unpenalized. These array primitives retain
  # the type and order of the historical dot products near the stopping rule.
  loss_score <- function(p) {
    logit <- np$matmul(design,p)
    penalty_gradient <- np$matmul(penalty,p)
    if (limited_memory) {
      slopes <- np$delete(p,0L)
      objective <- np$subtract(np$sum(np$logaddexp(0,logit)),np$matmul(logit,target))
      objective <- np$add(objective,np$multiply(1e-5,np$sum(np$square(slopes))))
    } else {
      signed <- np$where(flags,np$negative(logit),logit)
      objective <- np$add(np$sum(np$logaddexp(0,signed)),
                         np$matmul(np$matmul(np$multiply(.5,p),penalty),p))
    }
    residual <- np$subtract(special$expit(logit),target)
    gradient <- np$add(np$matmul(design$T,residual),penalty_gradient)
    reticulate::tuple(objective,gradient)
  }
  curvature <- function(p) {
    probability <- special$expit(np$matmul(design,p))
    variance <- np$multiply(probability,np$subtract(1,probability))
    weighted <- np$multiply(design,np$expand_dims(variance,1L))
    np$add(np$matmul(design$T,weighted),penalty)
  }
  if (limited_memory) {
    fit <- scipy$minimize(loss_score,np$array(initial),method="L-BFGS-B",jac=TRUE,
          options=reticulate::dict(ftol=1e-13,gtol=1e-7,maxiter=1500L,maxcor=20L))
  } else {
    fit <- scipy$minimize(loss_score,np$array(initial),method="trust-exact",jac=TRUE,hess=curvature,
                          options=reticulate::dict(gtol=1e-6,maxiter=500L))
  }
  success <- reticulate::py_to_r(fit$success)
  maximum <- max(abs(array_from_file(fit$jac)))
  detail <- list(success=as.logical(success),gradient=maximum,iterations=as.integer(reticulate::py_to_r(fit$nit)),
                 reason=as.character(reticulate::py_to_r(fit$message)))
  if (limited_memory && !success) return(list(solver=detail))
  if (!success && maximum>1e-5) stop(detail$reason," with maximum gradient ",maximum)

  # Verify the fitted score in base R. The probability of membership in
  # the opposite group supplies each overlap weight before normalization.
  coefficient <- array_from_file(fit$x)
  probability <- array_from_file(special$expit(np$matmul(design,fit$x)))
  derivative <- as.vector(crossprod(z,probability-case)) + 2e-5*c(0,coefficient[-1L])
  stopifnot(max(abs(plogis(z%*%coefficient)-probability))<1e-9,
            max(abs(derivative-array_from_file(fit$jac)))<1e-7)
  a <- (1-probability)*case
  b <- probability*control
  total_a <- as.numeric(reticulate::py_to_r(np$sum(np$array(a))))
  total_b <- as.numeric(reticulate::py_to_r(np$sum(np$array(b))))
  mass <- min(total_a/sum(case),total_b/sum(control))
  if (mass<=0) stop("No common support")
  a <- a/total_a
  b <- b/total_b
  imbalance <- max(abs(crossprod(a-b,z)))
  weak <- min(1/sum(a^2),1/sum(b^2))<15 || max(a,b)>.12
  status <- if (weak) "weak" else if (imbalance>.002) "imbalanced" else "balanced"
  diagnostics <- data.frame(status,error=imbalance,n_cov=length(kept),optimizer_ok=as.logical(success),
                            gradient=maximum,mass)
  list(a=a,b=b,diagnostics=diagnostics,solver=detail,coefficients=coefficient)
}
