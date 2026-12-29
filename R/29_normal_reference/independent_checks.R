# 29_normal_reference/independent_checks.R
# Use a separate linear-model parameterization for the direct
# refits. Return estimates and t limits so the caller can inspect
# disagreement at a point estimate or either interval endpoint.
source("shared/precision.R")
sample_interval <- function(response,s) {
  d <- data.frame(value=as.numeric(response),mutant=as.integer(s$condition=="mut"))
  if (uniqueN(s$collection)>1L) d$collection <- factor(s$collection)
  if (uniqueN(s$sex)>1L) d$sex <- factor(s$sex)
  fit <- lm(value~.,data=d)
  ci <- confint(fit,"mutant")
  stopifnot(fit$df.residual>0L,all(is.finite(coef(fit))),all(is.finite(ci)))
  data.table(estimate=unname(coef(fit)["mutant"]),low=ci[1,1],high=ci[1,2])
}
interval_gap <- function(current,previous) {
  fields <- c("estimate","low","high")
  stopifnot(nrow(current)==1L,nrow(previous)==1L)
  gap <- max(abs(as.matrix(current[,..fields])-as.matrix(previous[,..fields])))
  if (!is.finite(gap) || gap>1e-8) {
    print(current)
    print(previous)
    stop("Inspect the direct estimate and interval")
  }
  gap
}
