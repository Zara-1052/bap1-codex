# shared/stratified_overlap.R
# Logistic overlap weights with a separate intercept for each stratum.
# Each row is a physical locus. Return zero weights for unsupported
# strata and two unit-mass vectors ordered control then case. The caller
# names both arms and decides which covariates belong in each model.
stratified_overlap <- function(covariates,case,stratum,ridge=1e-4) {
  x <- as.matrix(covariates)
  storage.mode(x) <- "double"
  y <- as.integer(case)
  stopifnot(length(y)==nrow(x),length(y)==length(stratum),all(is.finite(x)),
            !anyNA(stratum),setequal(y,0:1),ridge>=0)

  # Give each arm the smaller cell's total weight within each stratum.
  # Before adding covariates, this keeps all supported strata balanced.
  ids <- match(stratum,sort(unique(stratum)))
  size <- matrix(tabulate(2L*(ids-1L)+y+1L,nbins=2L*max(ids)),ncol=2L,byrow=TRUE)
  small <- pmin(size[,1],size[,2])
  start <- small[ids]/size[cbind(ids,y+1L)]
  valid <- start>0
  if (!any(valid)) stop("No common stratum")
  w0 <- start[valid]
  labels <- y[valid]
  g <- match(ids[valid],sort(unique(ids[valid])))
  aggregate_by_group <- function(m) rowsum(m,g,reorder=TRUE)
  m <- x[valid,,drop=FALSE]
  centered <- if (ncol(m)) sweep(m,2,colMeans(m)) else m
  scale <- sqrt(colMeans(centered^2))
  keep <- scale>1e-9
  z <- centered[,keep,drop=FALSE]
  if (ncol(z)) z <- sweep(z,2,scale[keep],"/")

  # Solve the penalized logistic score with Newton steps. Only the slopes
  # receive a ridge penalty. The diagonal intercept block lets us eliminate
  # thousands of stratum effects before solving for the shared slopes.
  p <- numeric(ncol(z))
  alpha <- numeric(max(g))
  updates <- 0L
  objective <- function(eta,beta) {
    signed <- (1-2*labels)*eta
    sum(w0*(pmax(0,signed)+log1p(exp(-abs(signed)))))+.5*ridge*sum(beta^2)
  }
  for (iteration in 1:80) {
    eta <- alpha[g]+as.vector(z%*%p)
    probability <- plogis(eta)
    residual <- w0*(probability-labels)
    intercept_gradient <- as.vector(aggregate_by_group(residual))
    gradient <- as.vector(crossprod(z,residual))+ridge*p
    norm <- max(abs(intercept_gradient),abs(gradient))
    if (norm<2e-7) break
    curvature <- w0*probability*plogis(-eta)
    h <- as.vector(aggregate_by_group(curvature))
    if (any(h<=0)) stop("Zero curvature in stratum ",which(h<=0)[1])
    weighted <- curvature*z
    cross <- aggregate_by_group(weighted)
    partial <- crossprod(z,weighted)+diag(ridge,ncol(z))-crossprod(cross,cross/h)
    rhs <- gradient-as.vector(crossprod(cross,intercept_gradient/h))
    step <- as.vector(solve(partial,rhs))
    offset <- (intercept_gradient-as.vector(cross%*%step))/h
    direction <- offset[g]+as.vector(z%*%step)
    deviance <- objective(eta,p)
    accepted <- FALSE
    for (j in 0:31) {
      fraction <- 2^(-j)
      beta <- p-fraction*step
      if (objective(eta-fraction*direction,beta)<deviance+1e-10) {
        p <- beta
        alpha <- alpha-fraction*offset
        accepted <- TRUE
        updates <- iteration
        break
      }
    }
    if (!accepted) stop("No descent at iteration ",iteration)
  }
  if (norm>=2e-7) stop("No convergence at maximum score ",norm)

  # Multiply by the probability of belonging to the other arm.
  # Equal aggregate mass alone is insufficient. Check every stratum and
  # every standardized predictor after normalizing the two arms.
  weights <- matrix(0,2L,length(case),dimnames=list(c("control","case"),NULL))
  weights[1,valid] <- w0*(labels==0)*plogis(eta)
  weights[2,valid] <- w0*(labels==1)*plogis(-eta)
  mass <- rowSums(weights)
  if (min(mass)<=0) stop("No overlap mass")
  weights <- weights/mass
  diff <- weights[2,valid]-weights[1,valid]
  error <- sum(abs(aggregate_by_group(diff)))
  imbalance <- max(0,abs(crossprod(z,diff)))
  ess <- 1/rowSums(weights^2)
  stopifnot(min(weights)>=0,all(weights[1, ]*weights[2, ]==0),max(abs(rowSums(weights)-1))<1e-9)
  if (error>1e-5) stop("Residual stratum imbalance ",error)
  status <- if (min(ess)<100 || max(weights)>.025) "weak" else if (imbalance>.005) "imbalanced" else "supported"
  detail <- data.frame(n_control=sum(labels==0),n_case=sum(labels==1),strata=length(alpha),
      ess_control=unname(ess[1]),ess_case=unname(ess[2]),max_weight=max(weights),
      initial_mass=sum(small),overlap_mass=mean(mass),stratum_error=error,max_standardized=imbalance,
      gradient=norm,variables=length(p),updates,status)
  list(weights=weights,diagnostics=detail,initial=start,included=valid,slopes=setNames(p,colnames(z)),
       intercepts=setNames(alpha,sort(unique(stratum[valid]))))
}
