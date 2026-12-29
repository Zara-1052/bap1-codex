# 29_coding/library_contrasts.R
# Test a second group minus the first in independent preparations.
# The normal comparison is P94 minus P12. Mutant comparisons use
# measured collection dates and include sex when estimable.
source("29_gene_timing/gene_count_panels.R")
assay_model <- function(meta) {
  dates <- sort(unique(as.character(meta$collection)),method="radix")
  strata <- 1*outer(as.character(meta$collection),dates,"==")
  colnames(strata) <- dates
  comparison <- as.integer(meta$condition!=meta$condition[1L])
  x <- cbind(strata,comparison=comparison)
  alternative <- cbind(strata,male=as.integer(meta$sex=="male"),comparison=comparison)
  if (qr(alternative)$rank>qr(x)$rank) x <- alternative
  rownames(x) <- meta$key
  df <- nrow(x)-ncol(x)
  stopifnot(qr(x)$rank==ncol(x),df>=2L)
  inverse <- solve(crossprod(x))
  list(x=x,group=comparison,df=df,contrast=(inverse%*%t(x))[ncol(x),],variance=inverse[ncol(x),ncol(x)])
}
# The adjusted coefficient is a linear combination of individual
# contrasts. Apply those same coefficients to chromosome draws.
assay_estimate <- function(v,draws,model) {
  stopifnot(length(v)==nrow(model$x),ncol(draws)==length(v),all(is.finite(v)),all(is.finite(draws)))
  fit <- lm.fit(model$x,v)
  adjusted <- as.numeric(tail(fit$coefficients,1L))
  width <- qt(.975,model$df)*sqrt(model$variance*sum(fit$residuals^2)/model$df)
  chromosome <- as.numeric(draws%*%model$contrast)
  limits <- as.numeric(quantile(chromosome,c(.025,.975),type=7))
  first <- v[model$group==0L]
  second <- v[model$group==1L]
  unpaired <- mean(second)-mean(first)
  if (length(first)==length(second)) stopifnot(abs(adjusted-unpaired)<1e-8)
  independent <- independent_limits(list(first,second),c(-1,1))
  data.table(estimate=adjusted,low=adjusted-width,high=adjusted+width,df=model$df,unpaired=unpaired,
     welch_low=independent[1L],welch_high=independent[2L],chr_low=limits[1L],chr_high=limits[2L],
     first=mean(first),second=mean(second),cross_min=min(second)-max(first),cross_max=max(second)-min(first))
}
