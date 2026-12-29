# 61_state_mixture/entropy_balance.R
# Normalize normal counts on the current distant denominator. The
# sequence and control-lab covariates are separate sensitivity analyses.
source("shared/formats.R")
np_balance <- reticulate::import("numpy",convert=FALSE)
normalizer <- reticulate::import("scipy.special",convert=FALSE)
optimizer <- reticulate::import("scipy.optimize",convert=FALSE)

relative_signal <- function(values,anchor) sweep(values,2,colMeans(values[anchor,,drop=FALSE]),"/")
control_means <- function(signal) {
  lapply(pool_rows,function(j) {
    i <- j[!mutant[j]]
    (signal[,i[1]]+signal[,i[2]]+signal[,i[3]])/length(i)
  })
}

# The source stored CpG numbers as int16. Its log1p therefore used
# binary32. Other logarithms retain binary64 before column stacking.
sequence_covariates <- function(x) {
  gc <- x$gc/501
  log_cg <- array_from_file(np_balance$log1p(np_balance$asarray(x$cg,dtype="int16")))
  cbind(gc=gc,gc_sq=gc*gc,cg=log_cg,
        gene=array_from_file(np_balance$log1p(array(as.numeric(x$tss_distance)))),
        prox=as.numeric(x$tss_distance<=2000L),cgi=as.numeric(x$cgi),
        nearby=array_from_file(np_balance$log1p(array(as.numeric(x$nearby_peak)))),
        ctcf=as.numeric(x$external_ctcf),intergenic=as.numeric(x$annotation=="Intergenic"),
        margin=x$visible75/651)
}
balance_features <- function(profile,tech,control,classes,context) {
  features <- profile[,classes,drop=FALSE]
  if (context %in% c("context","baseline","scaled")) {
    extra <- c("P63mat","P14diff","P14mat")
    transformed <- array_from_file(np_balance$log1p(profile[,extra]))
    colnames(transformed) <- paste0("log_",extra)
    features <- cbind(features,tech,transformed)
  }
  if (context %in% c("baseline","scaled")) {
    stopifnot(length(control)==nrow(profile))
    features <- cbind(features,control=control,
      log_control=array_from_file(np_balance$log2(array(control+.25))))
    if (context=="scaled") {
      average <- array_from_file(np_balance$mean(profile[,other_states],axis=1L))
      expected <- .9*profile[,"P63mat"]+.1*average
      features[,classes] <- features[,classes]*((control+.25)/(expected+.25))
    }
  }
  stopifnot(!anyDuplicated(colnames(features)),all(is.finite(features)))
  features
}

# Center and whiten on the combined population. Discard only numerical
# zero-variance directions. Preserve array order through BLAS and the
# eigendecomposition because the optimizer can stop at different iterations.
whiten_profiles <- function(x) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  center <- array_from_file(np_balance$mean(x,axis=0L))
  centered <- sweep(x,2,center,"-")
  sd <- array_from_file(np_balance$std(centered,axis=0L))
  use <- sd>1e-10
  standardized <- sweep(centered[,use,drop=FALSE],2,sd[use],"/")
  values <- reticulate::r_to_py(standardized,convert=FALSE)
  correlation <- array_from_file(np_balance$matmul(np_balance$transpose(values),values))/nrow(x)
  eigen <- np_balance$linalg$eigh(correlation)
  roots <- array_from_file(eigen$eigenvalues)
  axes <- array_from_file(eigen$eigenvectors)
  keep <- roots>max(max(roots)*1e-10,1e-10)
  transform <- sweep(axes[,keep,drop=FALSE],2,sqrt(roots[keep]),"/")
  z <- array_from_file(np_balance$matmul(values,transform))
  stopifnot(max(abs(crossprod(z)/nrow(z)-diag(ncol(z))))<1e-4)
  z
}

# Return the two sets of normalized weights and support diagnostics.
# The coefficient sign is opposite in the two arms. Under fixed matching
# only the comparison arm changes. Keep the same L-BFGS-B line search.
balance_profiles <- function(first,second,method="overlap",ridge=1e-5) {
  n <- nrow(first)
  m <- nrow(second)
  stopifnot(n>1L,m>1L,method %in% c("fixed","overlap"))
  z <- whiten_profiles(rbind(first,second))
  a <- np_balance$ascontiguousarray(z[seq_len(n),,drop=FALSE])
  b <- np_balance$ascontiguousarray(z[n+seq_len(m),,drop=FALSE])
  if (method=="fixed") {
    wa <- np_balance$full(n,1/n)
    goal <- np_balance$mean(a,axis=0L)
  }
  # Normalized exponential weights. The derivative of the log
  # normalizer is the weighted mean of each column of the design.
  tilt <- function(x,beta,size) {
    score <- np_balance$matmul(x,beta)
    norm <- normalizer$logsumexp(score)
    list(cost=np_balance$subtract(norm,np_balance$log(size)),
         weights=np_balance$exp(np_balance$subtract(score,norm)))
  }
  objective <- function(beta) {
    right <- tilt(b,beta,m)
    if (method=="fixed") {
      cost_left <- np_balance$matmul(np_balance$negative(goal),beta)
      mean_left <- goal
    } else {
      left <- tilt(a,np_balance$negative(beta),n)
      cost_left <- left$cost
      mean_left <- np_balance$matmul(left$weights,a)
    }
    mismatch <- np_balance$subtract(np_balance$matmul(right$weights,b),mean_left)
    penalty <- np_balance$multiply(.5*ridge,np_balance$matmul(beta,beta))
    value <- np_balance$add(np_balance$add(right$cost,cost_left),penalty)
    gradient <- np_balance$add(mismatch,np_balance$multiply(ridge,beta))
    reticulate::tuple(value,gradient)
  }
  fit <- optimizer$minimize(objective,np_balance$zeros(ncol(z)),method="L-BFGS-B",jac=TRUE,
    options=reticulate::dict(ftol=1e-14,gtol=1e-8,maxiter=2000L,maxls=50L))
  if (!reticulate::py_to_r(fit$success) || max(abs(array_from_file(fit$jac)))>1e-4) {
    stop("Insufficient convergence for ",n," and ",m," sites. ",reticulate::py_to_r(fit$message))
  }
  wb <- tilt(b,fit$x,m)$weights
  if (method=="overlap") wa <- tilt(a,np_balance$negative(fit$x),n)$weights
  gap <- array_from_file(np_balance$matmul(wa,a))-array_from_file(np_balance$matmul(wb,b))
  x <- array_from_file(wa)
  y <- array_from_file(wb)
  beta <- array_from_file(fit$x)

  # Independently recover the fitted weights and penalized gradient in R.
  score <- as.vector(z%*%beta)
  softmax <- function(v) exp(v-max(v))/sum(exp(v-max(v)))
  expected_a <- if (method=="overlap") softmax(-score[seq_len(n)]) else rep(1/n,n)
  stopifnot(max(abs(expected_a-x),abs(softmax(score[n+seq_len(m)])-y))<1e-10,
            abs(sum(x)-1)<1e-10,abs(sum(y)-1)<1e-10,
            max(abs(-gap+ridge*beta-array_from_file(fit$jac)))<1e-10)
  support <- data.frame(ess_a=1/sum(x*x),ess_b=1/sum(y*y),largest_a=max(x),largest_b=max(y),
    norm=sqrt(sum(beta^2)),iterations=reticulate::py_to_r(fit$nit),max_standardized_gap=max(abs(gap)))
  list(wa=x,wb=y,support=support)
}
