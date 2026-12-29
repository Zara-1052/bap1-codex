# 29_polycomb/cross_design.R
# Entropy balancing of four groups, for the Polycomb and four-DNA
# comparisons. Input group labels are 0,1,2,3 (low/low, low/high,
# high/low, high/high). Each column of the returned weight matrix sums
# to one. Catch a rejected comparison with tryCatch(...,NoSupport=...).

NoSupport <- function(message) {
  stop(structure(list(message=message,call=NULL),class=c("NoSupport","error","condition")))
}

# A common variable needs three equations relative to group 0.
# For a pair-specific variable impose only the two requested equalities.
# Standardize by the population SD over all observations before assigning
# signs. Discard constants, retaining the original variable names.
balance_blocks <- function(d,group,common,within_u,within_k) {
  terms <- keys <- list()
  rows <- seq_along(group)
  comparisons <- list(common=list(c(0L,1L),c(0L,2L),c(0L,3L)),
                      within_u=list(c(0L,1L),c(2L,3L)),
                      within_k=list(c(0L,2L),c(1L,3L)))
  fields <- list(common=common,within_u=within_u,within_k=within_k)
  for (kind in names(fields)) {
    selected <- fields[[kind]]
    if (!length(selected)) next
    if (!all(selected %in% colnames(d))) stop("Unknown design columns ",paste(setdiff(selected,colnames(d)),collapse=", "))
    x <- if (is.matrix(d)) d[,selected,drop=FALSE] else vapply(selected,function(k)as.numeric(d[[k]]),numeric(length(rows)))
    storage.mode(x) <- "double"
    if (any(!is.finite(x))) {
      bad <- which(!is.finite(x),arr.ind=TRUE)[1L,]
      stop("Nonfinite design variable ",selected[bad[2L]]," at row ",bad[1L])
    }
    x <- sweep(x,2L,colMeans(x),"-")
    sigma <- sqrt(colMeans(x*x))
    use <- sigma>1e-11
    if (!any(use)) next
    z <- sweep(x[,use,drop=FALSE],2L,sigma[use],"/")
    for (pair in comparisons[[kind]]) {
      direction <- as.numeric(group==pair[2L])-as.numeric(group==pair[1L])
      i <- length(terms)+1L
      terms[[i]] <- z*direction
      keys[[i]] <- data.frame(left=pair[1L],right=pair[2L],variable=selected[use])
    }
  }
  if (!length(terms)) return(list(matrix=matrix(numeric(),length(rows),0L),
    names=data.frame(left=integer(),right=integer(),variable=character())))
  list(matrix=do.call(cbind,terms),names=do.call(rbind,keys))
}

# Maximize entropy within each arm. The dual is a sum of log mean
# exponentials. Its gradient is the vector of standardized imbalances,
# and its Hessian sums the weighted within-arm covariance matrices.
entropy_moments <- function(z,ids) {
  n <- nrow(z)
  p <- ncol(z)
  previous <- answer <- NULL
  evaluate <- function(theta) {
    if (!is.null(previous) && identical(previous,theta)) return(answer)
    predictor <- as.vector(z%*%theta)
    value <- 0
    w <- numeric(n)
    for (ix in ids) {
      eta <- predictor[ix]
      top <- max(eta)
      scale <- exp(eta-top)
      total <- sum(scale)
      w[ix] <- scale/total
      value <- value+top+log(total/length(ix))
    }
    previous <<- theta
    answer <<- list(value=value,weight=w,gradient=as.vector(crossprod(z,w)))
    answer
  }
  curvature <- function(prob) {
    # Remove each group's own mean. Form one positive semidefinite
    # cross-product after applying square-root observation weights.
    h <- matrix(0,p,p)
    for (ix in ids) {
      v <- z[ix,,drop=FALSE]
      mu <- as.vector(crossprod(v,prob[ix]))
      centered <- sweep(v,2L,mu,"-")
      h <- h+crossprod(centered*sqrt(prob[ix]))
    }
    h
  }
  list(evaluate=evaluate,curvature=curvature)
}

balance <- function(d,group,common=character(),within_u=character(),within_k=character(),min_ess=10) {
  if (nrow(d)!=length(group) || !all(group %in% 0:3)) stop("Supply one group from 0 to 3 per row")
  ids <- lapply(0:3,function(j)which(group==j))
  if (min(lengths(ids))<10L) NoSupport("An arm contains fewer than ten observations")
  blocks <- balance_blocks(d,group,common,within_u,within_k)
  a <- blocks$matrix
  initial <- 1/lengths(ids)[group+1L]
  w <- initial
  status <- list(n_terms=ncol(a),rank=0L,iterations=0L,converged=TRUE,status=0L,message="uniform")
  if (ncol(a)) {
    # Precondition on within-arm variation so redundant equations do
    # not force a singular fit. Check all original constraints below.
    covariance <- matrix(0,ncol(a),ncol(a))
    for (ix in ids) {
      v <- a[ix,,drop=FALSE]
      centered <- sweep(v,2L,colMeans(v),"-")
      covariance <- covariance+crossprod(centered)/length(ix)
    }
    axes <- eigen(covariance,symmetric=TRUE)
    keep <- rev(which(axes$values>max(1e-10,1e-10*max(axes$values))))
    if (!length(keep)) NoSupport("No within-arm variation in constraints")
    transform <- sweep(axes$vectors[,keep,drop=FALSE],2L,sqrt(axes$values[keep]),"/")
    z <- a%*%transform
    dual <- entropy_moments(z,ids)
    # R optim uses relative objective stopping. Its gradient evaluation
    # count and native status are retained separately from the archived
    # SciPy iteration trace. Check the same gradient threshold directly.
    fit <- optim(numeric(ncol(z)),function(t)dual$evaluate(t)$value,
                 function(t)dual$evaluate(t)$gradient,method="BFGS",
                 control=list(maxit=150L,reltol=1e-15))
    if (!is.finite(fit$value) || max(abs(fit$par))>1e4) NoSupport("Unbounded or nonfinite dual objective")
    theta <- fit$par
    current <- dual$evaluate(theta)
    before <- current$weight
    initial_norm <- max(abs(current$gradient))

    # Refine the moment equations by a damped Newton step. A full step
    # is the square, full-rank least-squares solution. If the covariance
    # loses rank, use its positive eigenspace and inspect every residual.
    evaluations <- 1L
    repeat {
      h <- dual$curvature(current$weight)
      slope <- current$gradient
      if (max(abs(crossprod(h,slope)))<1e-13 || evaluations>=30L) break
      step <- tryCatch(as.vector(solve(h,slope)),error=function(e) {
        eig <- eigen(h,symmetric=TRUE)
        use <- eig$values>max(eig$values)*.Machine$double.eps*ncol(h)
        rot <- eig$vectors[,use,drop=FALSE]
        as.vector(rot%*%(as.vector(crossprod(rot,slope))/eig$values[use]))
      })
      if (any(!is.finite(step))) NoSupport("Unsatisfied moment equations, nonfinite step")
      repeat {
        trial <- dual$evaluate(theta-step)
        evaluations <- evaluations+1L
        if (sum(trial$gradient^2)<sum(slope^2) || evaluations>=30L) break
        step <- step/2
      }
      if (sum(trial$gradient^2)>=sum(slope^2)) break
      theta <- theta-step
      current <- trial
      if (sqrt(sum(step^2))<=1e-11*(1e-11+sqrt(sum(theta^2)))) break
    }
    final <- max(abs(current$gradient))
    if (!is.finite(final) || final>1e-8) NoSupport("Unsatisfied moment equations after R refinement")
    w <- current$weight
    status <- list(n_terms=ncol(a),rank=ncol(z),iterations=unname(fit$counts["gradient"]),
        converged=TRUE,status=1L,message="R moment equations satisfied",dual_value=current$value,
        bfgs_success=fit$convergence==0L,bfgs_status=fit$convergence,
        bfgs_message=if(is.null(fit$message)) "R optim BFGS" else fit$message,
        n_refine=evaluations,final_gradient=final,max_weight_change=max(abs(w-before)),
        bfgs_gradient=initial_norm,met_gradient_target=initial_norm<=2e-9)
  }
  if (any(!is.finite(w)) || min(w)<=0) NoSupport("Weights at numerical boundary")
  weights <- vapply(0:3,function(j)w*(group==j),numeric(length(group)))
  stopifnot(max(abs(colSums(weights)-1))<1e-8)
  effective <- 1/colSums(weights^2)
  info <- blocks$names
  info$raw <- as.vector(crossprod(a,initial))
  info$matched <- as.vector(crossprod(a,w))
  worst <- max(0,abs(info$matched))
  status$max_smd <- worst
  status$minimum_ess <- min(effective)
  status$maximum_weight <- max(w)
  if (worst>1e-6) NoSupport(sprintf("Original balance residual %.15g after %d iterations",worst,status$iterations))
  if (min(effective)<min_ess || max(w)>.35)
    NoSupport(sprintf("Concentrated fit, minimum ESS %.4f, largest weight %.4f",min(effective),max(w)))
  list(weights=weights,status=status,constraints=info)
}

# With a single binary covariate there is a closed-form common log odds.
# Check both this target and the uniform per-row probability within cells.
direct_test <- function(d,group) {
  x <- as.numeric(d[["protein_body"]])
  fractions <- vapply(0:3,function(j)mean(x[group==j]),numeric(1))
  stopifnot(min(fractions)>0,max(fractions)<1,min(fractions)<max(fractions))
  target <- plogis(mean(qlogis(fractions)))
  fit <- balance(d,group,common="protein_body")
  attained <- as.vector(crossprod(x,fit$weights))
  stopifnot(max(abs(attained-target))<1e-7)
  for (j in 0:3) for (flag in 0:1) {
    use <- group==j & x==flag
    expected <- (if (flag==1L) target else 1-target)/sum(use)
    stopifnot(max(abs(fit$weights[use,j+1L]-expected))<1e-8)
  }
  data.frame(group=0:3,fraction=fractions,target,attained)
}
