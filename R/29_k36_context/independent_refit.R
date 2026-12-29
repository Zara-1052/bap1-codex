# 29_k36_context/independent_refit.R
# Reconstruct the validation calculation from the count tables.
# Use ordinary linear equations and a rank-sum AUC identity.
source("shared/measurements.R")
source("shared/precision.R")
# A native float32 token only guarantees an exact return to
# single precision. Recreate that decimal representation for
# the historical cross-language handoff.
single_token <- function(x) {
  np <- reticulate::import("numpy",convert=FALSE)
  text <- np$array(x,dtype="float32")$astype("str")$tolist()
  as.numeric(unlist(reticulate::py_to_r(text)))
}
refit_target <- function(y,group) {
  i <- switch(group,all=1:4,A=1:2,B=3:4)
  mutant <- rowMeans(y[,4L+i])
  cbind(mutant=mutant,difference=mutant-rowMeans(y[,i]))
}
refit_design <- function(data,keep,ranked) {
  for (name in ranked) {
    x <- data[,name]
    ref <- x[keep]
    left <- length(ref)-findInterval(-x,sort(-ref))
    right <- findInterval(x,sort(ref))
    percentile <- .5*(left+right)/length(ref)
    stopifnot(max(abs(percentile[keep]-(rank(ref)-.5)/length(ref)))<1e-12)
    data[,name] <- percentile
  }
  centered <- sweep(data,2L,colMeans(data[keep,]),"-")
  spread <- sqrt(colMeans(centered[keep,]^2))
  spread[spread==0] <- 1
  sweep(centered,2L,spread,"/")
}
# Refit each feature family on the other 18 chromosomes
# using a linear system with the same fixed ridge penalty.
refit_all <- function(x,y,chrom,features,ranked) {
  mu <- matrix(NA_real_,nrow(x),ncol(y))
  fitted <- array(NA_real_,c(nrow(x),ncol(y),length(features)),
          dimnames=list(NULL,colnames(y),names(features)))
  for (chr in unique(chrom)) {
    keep <- chrom!=chr
    train <- refit_design(x,keep,ranked)
    center <- colMeans(y[keep,])
    residual <- sweep(y[keep,],2L,center,"-")
    mu[!keep,] <- matrix(center,nrow=sum(!keep),ncol=ncol(y),byrow=TRUE)
    for (name in names(features)) {
      fields <- features[[name]]
      design <- train[keep,fields,drop=FALSE]
      regularized <- crossprod(design)+diag(.03*sum(keep),ncol(design))
      beta <- solve(regularized,crossprod(design,residual))
      fitted[!keep,,name] <- sweep(train[!keep,fields,drop=FALSE]%*%beta,2L,center,"+")
    }
  }
  stopifnot(all(is.finite(mu)),all(is.finite(fitted)))
  list(fitted=fitted,mu=mu)
}
rank_auc <- function(score,positive) {
  n <- sum(positive)
  (sum(rank(score)[positive])-n*(n+1)/2)/n/sum(!positive)
}
cutoff_range <- function(score,positive,n) {
  cutoff <- sort(score,decreasing=TRUE)[n]
  tied <- score==cutoff
  slots <- n-sum(score>cutoff)
  fixed <- sum(score>cutoff & positive)
  c(fixed+max(0,slots-sum(tied & !positive)),fixed+min(slots,sum(tied & positive)))
}
