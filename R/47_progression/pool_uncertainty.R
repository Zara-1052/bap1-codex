# 47_progression/pool_uncertainty.R
# Compare the lower (inclusive) and upper (strict) fifths. Omit only
# nonfinite reference values. The grouping precedes DNA share filters.
outer_fifths <- function(reference,eligible) {
  valid <- eligible & is.finite(reference)
  cuts <- quantile(reference[valid],c(.2,.8),names=FALSE)
  stopifnot(cuts[1]<cuts[2])
  list(high=valid & reference>cuts[2],low=valid & reference<=cuts[1])
}

# One mean per pool. The response can also be the difference between
# two gene groups in the same pool. Covariates are common across genes.
pool_interval <- function(values,meta) {
  stopifnot(length(values)==8,nrow(meta)==8,length(unique(meta$stage))==1,all(is.finite(values)))
  design <- cbind(intercept=1,genotype=as.numeric(meta$condition=="mutant"),
                  male=as.numeric(meta$sex=="male"))
  if (meta$stage[1]=="adult") design <- cbind(design,batch2=as.numeric(meta$batch==2))
  fit <- lm.fit(design,values)
  df <- fit$df.residual
  estimate <- unname(fit$coefficients[2])
  se <- sqrt(sum(fit$residuals^2)/df*solve(crossprod(design))[2,2])
  h <- qt(.975,df)*se
  ctrl <- mean(values[1:4])
  mut <- mean(values[5:8])
  pairs <- values[5:8]-values[1:4]
  stopifnot(abs(estimate-(mut-ctrl))<1e-10)
  data.frame(delta=estimate,se=se,lo=estimate-h,hi=estimate+h,ctrl=ctrl,mut=mut,df=df,
             paired_min=min(pairs),paired_max=max(pairs))
}
