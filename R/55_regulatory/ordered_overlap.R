# 55_regulatory/ordered_overlap.R
# Re-evaluate the weights from shared/stratified_overlap.R in the
# historical reduction order. The paired R and archive checks let us
# separate a change of last printed digit from a different fitted model.
# 55b2 exports weights and 59j also keeps the support of each fit.
ordered_overlap <- function(covariates,case,stratum,ridge=1e-4,diagnostics=FALSE) {
  np <- reticulate::import("numpy",convert=FALSE)
  sp <- reticulate::import("scipy.special",convert=FALSE)
  contiguous <- function(x) np$ascontiguousarray(x,dtype="float64")
  column_major <- function(x) np$asfortranarray(x,dtype="float64")
  vector <- function(x) np$array(as.numeric(x))
  dot <- function(a,b) array_from_file(np$matmul(a,b))
  logistic <- function(x) array_from_file(sp$expit(vector(x)))
  x <- as.matrix(covariates)
  storage.mode(x) <- "double"
  stopifnot(all(is.finite(x)),!anyNA(stratum),all(c(TRUE,FALSE) %in% case))

  # Retain only four-level cells containing both chromatin groups.
  id <- match(stratum,sort(unique(stratum)))
  size <- matrix(tabulate(2L*(id-1L)+as.integer(case)+1L,nbins=max(id)*2L),ncol=2L,byrow=TRUE)
  mass <- pmin(size[,1],size[,2])
  start <- mass[id]/size[cbind(id,as.integer(case)+1L)]
  use <- which(start>0)
  arm <- as.numeric(case[use])
  g <- match(id[use],sort(unique(id[use])))
  w <- start[use]
  sum_by_cell <- function(y) rowsum(y,g,reorder=TRUE)
  m <- contiguous(x[use, ,drop=FALSE])
  scale <- array_from_file(np$std(m,axis=0L))
  center <- array_from_file(np$mean(m,axis=0L))
  z <- sweep(x[use, ,drop=FALSE],2L,center)
  z <- sweep(z[,scale>1e-9,drop=FALSE],2L,scale[scale>1e-9],"/")
  design <- column_major(z)
  alpha <- numeric(max(g))
  p <- numeric(ncol(z))

  # Unpenalized cell intercepts. Eliminate them from each Newton
  # system and halve the step until the penalized loss decreases.
  loss <- function(eta,p) {
    likelihood <- np$logaddexp(0,vector((1-2*arm)*eta))
    as.numeric(reticulate::py_to_r(np$matmul(vector(w),likelihood)))+
         .5*ridge*as.numeric(reticulate::py_to_r(np$matmul(vector(p),vector(p))))
  }
  for (iteration in 1:80) {
    eta <- alpha[g]+dot(design,vector(p))
    prob <- logistic(eta)
    residual <- w*(prob-arm)
    a <- as.vector(sum_by_cell(residual))
    b <- dot(design$T,vector(residual))+ridge*p
    if (max(abs(a),abs(b))<2e-7) break
    curvature <- w*prob*logistic(-eta)
    h <- as.vector(sum_by_cell(curvature))
    stopifnot(min(h)>0)
    weighted <- z*curvature
    cross <- sum_by_cell(weighted)
    block <- contiguous(cross)
    H <- dot(design$T,column_major(weighted))+diag(ridge,ncol(z))-dot(block$T,contiguous(cross/h))
    rhs <- b-dot(block$T,vector(a/h))
    step <- array_from_file(np$linalg$solve(contiguous(H),vector(rhs)))
    offset <- (a-dot(block,vector(step)))/h
    direction <- offset[g]+dot(design,vector(step))
    old <- loss(eta,p)
    accepted <- FALSE
    for (j in 0:31) {
      rate <- 2^(-j)
      trial <- p-rate*step
      if (loss(eta-rate*direction,trial)<old+1e-10) {
        p <- trial
        alpha <- alpha-rate*offset
        accepted <- TRUE
        break
      }
    }
    if (!accepted) stop("No descent at ",iteration)
  }
  stopifnot(max(abs(a),abs(b))<2e-7)
  # Normalize each complete row, including its zero cells. The location
  # of those zeros affects the order in the historical pairwise sum.
  weights <- matrix(0,2L,length(case))
  weights[1,use] <- w*(arm==0)*logistic(eta)
  weights[2,use] <- w*(arm==1)*logistic(-eta)
  totals <- array_from_file(np$sum(contiguous(weights),axis=1L))
  weights <- weights/totals
  stopifnot(max(abs(rowSums(weights)-1))<1e-9,sum(abs(sum_by_cell(weights[2,use]-weights[1,use])))<1e-5)
  if (!diagnostics) return(weights)

  # Screen small effective groups before judging the remaining
  # imbalance. The score is measured at the final Newton iteration.
  difference <- weights[2,use]-weights[1,use]
  cell_error <- sum(abs(sum_by_cell(difference)))
  imbalance <- max(abs(dot(vector(difference),design)))
  ess <- 1/array_from_file(np$sum(contiguous(weights^2),axis=1L))
  status <- if (min(ess)<100 || max(weights)>.025) "weak" else
      if (imbalance>.005) "imbalanced" else "supported"
  detail <- data.frame(n_control=sum(arm==0),n_case=sum(arm==1),strata=length(alpha),
    ess_control=ess[1],ess_case=ess[2],max_weight=max(weights),initial_mass=sum(mass),
    overlap_mass=mean(totals),stratum_error=cell_error,max_standardized=imbalance,
    gradient=max(abs(a),abs(b)),variables=length(p),updates=iteration-1L,status)
  list(weights=weights,diagnostics=detail)
}
