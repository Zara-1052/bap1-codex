# 29_visibility/scale_responses.R
# Pair responses with the previously selected high and low groups.
# A summit belongs to one population. Each flank can instead be
# the high or low side in different replicate allocations.
source("29_visibility/reference_models.R")
scale_fields <- c("region","population","driver","baseline")
reference_weights <- function(family) {
  path <- file.path(out,paste0("k36_metrics_",family,"_weights.tsv.gz"))
  weights <- fread(path)
  stopifnot(!anyDuplicated(weights,by=c(scale_fields,"landmark")))
  split(weights,by=scale_fields)
}

# Fraction and ordering give ties half credit. Zero paired
# counts also receive one-half, retaining their nominated mass.
side_values <- function(left,right,w) {
  x <- w[,1L]
  y <- w[,2L]
  stopifnot(identical(dim(left),dim(right)),nrow(left)==nrow(w),all(abs(colSums(w)-.5)<1e-10))
  same <- left+right
  fraction <- left/same
  fraction[same==0] <- .5
  order <- (1+sign(left-right))/2
  list(upper=left*x+right*y,lower=left*y+right*x,
       meanlog=(x-y)*(log2(left+.25)-log2(right+.25)),
       share=100*(x*fraction+y*(1-fraction)),ordering=100*(x*order+y*(1-order)))
}
measured_response <- function(observations,w,chrom,draws) {
  if (length(observations)==1L) {
    y <- observations[[1L]]
    return(list(ratio=population_contrast(y,w[,1L],w[,2L],chrom,draws,"ratio"),
                meanlog=population_contrast(y,w[,1L],w[,2L],chrom,draws,"meanlog",.25)))
  }
  stopifnot(identical(names(observations),c("left","right")))
  sample <- function(x)chromosome_totals(x,chrom,draws)
  contribution <- side_values(observations$left,observations$right,w)
  upper <- contribution$upper
  lower <- contribution$lower
  stopifnot(min(colSums(upper),colSums(lower))>0)
  result <- list(ratio=list(value=log2(colSums(upper)/colSums(lower)),boot=log2(sample(upper)/sample(lower))))
  mass <- as.vector(sample(rowSums(w)))
  for (measure in c("meanlog","share","ordering")) {
    y <- contribution[[measure]]
    result[[measure]] <- list(value=colSums(y),boot=sample(y)/mass)
  }
  result
}

# Thinned profiles have a site, library and trial axis. The
# center comparison retained only the pooled ratio. Keep the
# other two non-log summaries for the flank comparison.
trial_response <- function(observations,w) {
  shape <- dim(observations[[1L]])
  stopifnot(length(shape)==3L)
  values <- lapply(observations,function(x)matrix(x,nrow=shape[1L]))
  if (length(values)==1L) {
    x <- crossprod(w,values[[1L]])
    result <- list(ratio=log2(x[1L,]/x[2L,]))
  } else {
    pair <- side_values(values$left,values$right,w)
    result <- list(ratio=log2(colSums(pair$upper)/colSums(pair$lower)),
              share=colSums(pair$share),ordering=colSums(pair$ordering))
  }
  lapply(result,function(v)list(value=matrix(v,shape[2L],shape[3L]),boot=NULL))
}

# For the transformed full assay summaries, fit each age with
# its own collection design. A paired change of estimator is
# first subtracted within each library and chromosome sample.
score_ages <- function(response,meta,stamp) {
  estimates <- samples <- fitted <- list()
  for (age in c("early","adult")) {
    idx <- which(meta$assay==age)
    z <- meta[idx]
    value <- response$value[idx]
    fit <- reference_fit(value,z,response$boot[,idx])
    fitted[[age]] <- fit
    estimates[[age]] <- cbind(stamp,age=age,fit$row)
    samples[[age]] <- cbind(stamp,age=age,z[,.(sample=key,collection,sex,condition)],score=value)
  }
  estimates$interaction <- cbind(stamp,age="adult_minus_early",reference_age(fitted$early,fitted$adult))
  list(effects=rbindlist(estimates,use.names=TRUE),samples=rbindlist(samples))
}
