# 94_chipseeker/clustered_logit.R
# Model feature presence at the measured peak. The design for each fit
# explicitly includes up and down versus the remaining tests, with or
# without a quadratic in log10 full width. Cluster by chromosome.
feature_odds <- function(d,y,adjust=TRUE) {
  stopifnot(is.logical(y),length(y)==nrow(d),!anyNA(y),all(d$peak_width>0))
  design <- cbind(intercept=1,up=as.numeric(d$cls=="up"),down=as.numeric(d$cls=="down"))
  if (adjust) {
    lw <- log10(d$peak_width)
    design <- cbind(design,lw,lw2=lw^2)
  }
  response <- as.numeric(y)
  fit <- glm.fit(design,response,family=binomial(),control=glm.control(epsilon=1e-12,maxit=50L))
  stopifnot(fit$converged,fit$rank==ncol(design))
  p <- fit$fitted.values
  # Sum score contributions within a chromosome *before* taking the
  # outer products. Preserve first-observed cluster order for inspection.
  chromosome <- match(d$chr,unique(d$chr))-1L
  scores <- rowsum(design*(response-p),chromosome,reorder=FALSE)
  information <- crossprod(design,design*as.numeric(p*(1-p)))
  inverse <- solve(information)
  g <- nrow(scores)
  n <- nrow(design)
  correction <- g/(g-1)*(n-1)/(n-ncol(design))
  covariance <- correction*inverse%*%crossprod(scores)%*%inverse
  list(uid=d$uid,x=design,y=response,chrom=chromosome,beta=coef(fit),probability=p,
       clusters=unique(d$chr),scores=scores,correction=correction,covariance=covariance,
       converged=fit$converged,iterations=fit$iter)
}
