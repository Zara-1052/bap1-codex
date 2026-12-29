# 29_marker_signals/count_balance.R
# Additional terms constrain the same comparisons on library-specific
# raw and log scales. Each setting retains the original K36 selection.
source("29_marker_signals/match_k36.R")
count_stages <- list(ac="ac",dual=c("ac","ub"),triple=c("ac","ub","me1"))
count_adjustments <- list(original=character(),visibility="visibility",ac=c("visibility","ac"),
            ub=c("visibility","ub"),ac_ub=c("visibility","ac","ub"),
            ac_ub_me1=c("visibility","ac","ub","me1"))
count_prefix <- function(stage) {
  base <- if (stage=="ac") marker_root else file.path(marker_root,"extension")
  file.path(base,paste0("condition_counts_",stage,"_"))
}
assay_columns <- function(assay,samples) {
  c(paste(assay,"cpm",samples,sep="_"),paste(assay,"log",samples,sep="_"))
}

# Center arm 1 is the high group. In a paired comparison arm 1 is
# left and arm 2 is right. Use the positive side of a right-minus-left
# measurement to establish the sign of a covariate difference.
count_study <- function(d,k36,band,scheme,fields,workers=1L) {
  terms <- count_adjustments[[scheme]]
  extras <- if (length(terms)) do.call(cbind,fields[terms]) else matrix(numeric(),nrow(d),0L)
  stopifnot(!anyDuplicated(colnames(extras)),nrow(extras)==nrow(d))
  key <- data.table(region=band,adjust=scheme,n_regions=nrow(d),n_features=ncol(extras))
  if (band=="center") {
    fit <- balance_center(d,k36,scheme,extras,workers)
    weights <- fit$weights
    support <- fit$support
    failed <- fit$failures
    support[,c("supported","held","minimum_ess"):=list(TRUE,reserved,pmin(ess_high,ess_low))]
    picks <- fit$picks
    if (!is.null(weights)) signed <- weights[,1L]-weights[,2L]
  } else {
    x <- copy(d)
    extra_names <- colnames(extras)
    if (length(terms)) {
      columns <- side_field(band,extra_names)
      stopifnot(!any(columns %in% colnames(x)))
      x[,(columns):=as.data.table(extras)]
    }
    fit <- side_comparison(x,"k36me2",band,"local",.25,k36_splits(k36[[band]]),extra=extra_names)
    support <- fit$audit[supported==TRUE]
    support[,c("tag","held","minimum_ess"):=list(scheme,holdout,pmin(ess_left,ess_right))]
    failed <- if ("reason" %in% names(fit$audit))
      fit$audit[supported==FALSE,.(tag=scheme,split,error=reason)] else
        data.table(tag=character(),split=integer(),error=character())
    picks <- lapply(fit$picks,function(pick)
        list(landmark=x$landmark[pick$index],high=pick$right,upper=pick$weight*pick$right,
             lower=pick$weight*(!pick$right),columns=pick$columns))
    weights <- if (!is.null(fit$weights)) as.matrix(fit$weights[,.(left,right)]) else NULL
    if (!is.null(weights)) signed <- weights[,2L]-weights[,1L]
    support[,region:=NULL]
  }
  stopifnot(nrow(support)+nrow(failed)==36L)
  result <- list(support=cbind(key,support),picks=picks)
  if (nrow(failed)) result$failed <- cbind(key,failed)
  if (is.null(weights)) return(result)
  differences <- lapply(names(fields),function(term) {
    value <- fields[[term]]
    matched <- term %in% terms
    diff <- colSums(signed*value)
    if (matched && any(abs(diff)>1e-6)) stop("Imbalance ",scheme," ",colnames(value)[which.max(abs(diff))])
    cbind(key,data.table(term=term,matched=matched,variable=colnames(value),difference=diff))
  })
  result$checks <- rbindlist(differences)
  result$weights <- data.table(region=band,adjust=scheme,landmark=d$landmark,
                               first=weights[,1L],second=weights[,2L])
  result
}
