# 61_state_mixture/four_way_balance.R
# Every contrast is on log2 means in GB, GA, LB, LA order.
# For instance, the interaction compares GB/GA with LB/LA.
four_contrasts <- rbind(GB_vs_GA=c(1,-1,0,0),LB_vs_LA=c(0,0,1,-1),
  GB_vs_LB=c(1,0,-1,0),GA_vs_LA=c(0,1,0,-1),LB_vs_GA=c(0,-1,1,0),GB_vs_LA=c(1,0,0,-1),
  histone_mean=c(.5,-.5,.5,-.5),history_mean=c(.5,.5,-.5,-.5),interaction=c(1,-1,-1,1))
colnames(four_contrasts) <- c("GB","GA","LB","LA")
stopifnot(all(rowSums(four_contrasts)==0))

# Three free coefficient vectors determine a fourth with the opposite
# sum. A zero derivative therefore targets a common weighted mean in
# all four groups, up to the 1e-5 quadratic regularization.
balance_four <- function(features,ids) {
  x <- whiten_profiles(features)
  width <- ncol(x)
  group <- rep(1:4,lengths(ids))
  split <- lapply(1:4,function(k) np_balance$ascontiguousarray(x[group==k,,drop=FALSE]))
  evaluate <- function(theta) {
    parameters <- matrix(array_from_file(theta),3L,width,byrow=TRUE)
    last <- -(parameters[1,]+parameters[2,]+parameters[3,])
    parameters <- rbind(parameters,last)
    value <- 0
    derivative <- matrix(0,4L,width)
    means <- matrix(0,4L,width)
    weights <- list()
    for (j in 1:4) {
      beta <- array(parameters[j,])
      score <- np_balance$matmul(split[[j]],beta)
      norm <- normalizer$logsumexp(score)
      w <- np_balance$exp(np_balance$subtract(score,norm))
      weights[[j]] <- array_from_file(w)
      adjusted <- reticulate::py_to_r(np_balance$subtract(norm,np_balance$log(length(ids[[j]]))))
      penalty <- .5e-5*reticulate::py_to_r(np_balance$matmul(beta,beta))
      value <- value+(adjusted+penalty)
      means[j,] <- array_from_file(np_balance$matmul(w,split[[j]]))
      derivative[j,] <- means[j,]+1e-5*parameters[j,]
    }
    gradient <- sweep(derivative[1:3,],2,derivative[4,],"-")
    list(score=value,gradient=as.vector(t(gradient)),weights=weights,
         gap=max(apply(means,2,function(v) diff(range(v)))))
  }
  objective <- function(theta) {
    fit <- evaluate(theta)
    reticulate::tuple(fit$score,array(fit$gradient))
  }
  fit <- optimizer$minimize(objective,np_balance$zeros(3L*width),jac=TRUE,method="L-BFGS-B",
    options=reticulate::dict(maxiter=4000L,gtol=1e-8,ftol=1e-14,maxls=50L))
  if (!reticulate::py_to_r(fit$success) || max(abs(array_from_file(fit$jac)))>1e-4)
    stop(reticulate::py_to_r(fit$message))
  answer <- evaluate(fit$x)
  stopifnot(max(abs(vapply(answer$weights,sum,0)-1))<1e-10)
  list(weights=answer$weights,gap=answer$gap)
}
four_settings <- function() {
  scenarios <- list()
  for (code in screens) for (distal in c(FALSE,TRUE)) {
    scenarios[[length(scenarios)+1L]] <- data.frame(split=code,distal=distal,method=c("none",rep("states",3L)),
      train=c("both",series),control_train="none",bulk_test="all")
  }
  for (arm in series) {
    scenarios[[length(scenarios)+1L]] <- data.frame(split="11",distal=FALSE,
      method=c("granule","context","control","control"),train=arm,
      control_train=c("none","none","March","July"),bulk_test=c("all","all","July","March"))
  }
  do.call(rbind,scenarios)
}

# The held-out laboratory inference uses only six observations. On the
# full set, retain the collection-specific changes as well.
four_effects <- function(elements,ids,weights,relative,test) {
  signal <- t(vapply(1:4,function(k) weighted_signal(weights[[k]],relative[ids[[k]],]),numeric(12)))
  stopifnot(min(signal)>0)
  colnames(signal) <- bulk_names
  ratios <- four_contrasts%*%log2(signal)
  estimate <- function(y) if (test=="all") library_effect(y) else single_collection(y,test)
  omission <- matrix(NA_real_,nrow(four_contrasts),19L)
  use <- test=="all" | batch==test
  for (j in seq_along(autosomes)) {
    omit <- autosomes[j]
    reduced <- lapply(1:4,function(k) {
      keep <- elements$chrom[ids[[k]]]!=omit
      w <- weights[[k]][keep]
      if (sum(w)<1e-9) return(rep(NA_real_,12))
      weighted_signal(w,relative[ids[[k]][keep],,drop=FALSE])/sum(w)
    })
    counts <- do.call(rbind,reduced)
    if (anyNA(counts) || min(counts)<=0) return(list(result=NULL,signal=signal))
    scores <- four_contrasts%*%log2(counts)
    omission[,j] <- rowMeans(scores[,use & mutant])-rowMeans(scores[,use & !mutant])
  }
  result <- do.call(rbind,lapply(seq_len(nrow(ratios)),function(i) {
    fit <- estimate(ratios[i,])
    data.frame(contrast=rownames(ratios)[i],fit,chromosome_interval(fit$effect,omission[i,]))
  }))
  list(result=result,signal=signal)
}

# Among the six two-group contrasts, evaluate the most favorable
# change possible with arbitrary mixtures in each reference family.
four_ranges <- function(profile,ids,weights,role) {
  g <- t(vapply(1:4,function(k) weighted_profile(weights[[k]],profile[ids[[k]],]),numeric(length(state_names))))
  colnames(g) <- state_names
  bounds <- do.call(rbind,lapply(1:6,function(k) {
    a <- g[four_contrasts[k,]==1,]
    b <- g[four_contrasts[k,]== -1,]
    data.frame(contrast=rownames(four_contrasts)[k],role=role,
      span_all=profile_range(a,b,state_names),span_granule=profile_range(a,b,granule_states),
      span70=profile_range(a,b,state_names,.7))
  }))
  list(profile=data.frame(group=names(ids),g,role=role),bounds=bounds)
}
