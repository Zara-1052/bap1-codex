# 68_amount/estimate_slopes.R
# Fit the same slopes after aggregating chromosome cross-products.
source("68_amount/analysis_sets.R")
source("53_sequence/within_window.R")
source("45_acquisition/genomic_intervals.R")
nano_models <- model_terms[c("common","joint","formation","titration")]
fit_fields <- c("version","kind","group","split","sample")
sum_products <- function(a,b) Map("+",a,b)
# Construct an index for all observed groups. Missing groups on a
# chromosome contribute no observations and no cross-products.
stack_chromosomes <- function(stage,chromosomes=autosomes) {
  runs <- lapply(chromosomes,function(chr) readRDS(moment_path(stage,chr)))
  data <- dplyr::bind_rows(lapply(runs,"[[","meta"))
  stopifnot(!anyDuplicated(data[c("chrom",fit_fields)]))
  products <- unlist(lapply(runs,"[[","products"),recursive=FALSE,use.names=FALSE)
  id <- do.call(paste,c(data[fit_fields],sep=":"))
  index <- split(seq_along(id),match(id,unique(id)))
  meta <- data[!duplicated(id),fit_fields]
  first <- vapply(index,function(i) i[1],1L)
  stopifnot(all(first==which(!duplicated(id))))
  counts <- rowsum(as.matrix(data[c("dyads","tiles")]),id,reorder=FALSE)
  meta <- data.frame(meta,counts,row.names=NULL)
  sets <- lapply(index,function(i) setNames(products[i],data$chrom[i]))
  list(meta=meta,sets=unname(sets))
}
# For a given sample, screen and window class, fit all response
# columns together. The weighted share uses the composition numerator.
estimate_slopes <- function(m,kind,version) {
  terms <- if (kind=="strand") predictors[1:7] else
    if (version %in% c("no_extra","palindrome_reduced")) predictors[1:8] else predictors
  xx <- m$cov[terms,terms]
  xy <- m$cross[terms,]
  tx <- m$tcov[terms,terms]
  total <- m$total[1]
  stopifnot(total>0,m$total[2]>0,min(diag(xx),diag(tx))>0)
  level <- c(m$ysum/total,m$total[3]/m$total[2])
  slopes <- cbind(xy/diag(xx),share_weighted=xy[,"composition"]/diag(tx))
  rownames(slopes) <- paste("marginal",terms)
  result <- rbind("level mean"=level,slopes)
  conditions <- matrix(0,length(nano_models),2,dimnames=list(names(nano_models),
                 c("maximum_condition","maximum_weighted_condition")))
  for (model in names(nano_models)) {
    variables <- intersect(nano_models[[model]],terms)
    design <- xx[variables,variables]
    weighted <- tx[variables,variables]
    conditions[model,] <- c(kappa(design,exact=TRUE),kappa(weighted,exact=TRUE))
    if (max(conditions[model,])>=1e6) stop("Unstable fit for ",version," ",kind," ",model)
    response <- xy[variables,]
    coefs <- cbind(solve(design,response),
                   share_weighted=solve(weighted,response[,"composition"]))
    rownames(coefs) <- paste(model,variables)
    result <- rbind(result,coefs)
    if (model %in% c("joint","titration")) {
      # Sum both partially adjusted TET coefficients. Recompute that
      # sum on each omission to preserve their covariance.
      result <- rbind(result,coefs[3,]+coefs[4,])
      rownames(result)[nrow(result)] <- paste(model,"both_TET")
    }
    if (model=="common" && kind=="strand") {
      # A secondary fit allows a common plus-minus offset. Do not
      # estimate a weighted share with this offset.
      sx <- m$xsum[variables]
      with_intercept <- solve(design-tcrossprod(sx)/total,response-outer(sx,m$ysum)/total)
      intercept <- (m$ysum-as.vector(crossprod(sx,with_intercept)))/total
      extra <- cbind(rbind(intercept,with_intercept),share_weighted=0)
      rownames(extra) <- paste("orientation",c("offset",variables))
      result <- rbind(result,extra)
    }
  }
  colnames(result) <- nano_outcomes
  stopifnot(all(is.finite(result)),max(abs(result[,"H"]-result[,"amount"]-result[,"composition"]))<1e-7)
  result[,nano_outcomes!="valid"] <- result[,nano_outcomes!="valid"]*100
  list(estimate=result,conditions=conditions)
}

# Full model and nineteen deletions. The output has axes of omitted
# chromosome, model term and outcome. Absent chromosomes leave the
# full model unchanged. A chromosome is never counted as a mouse.
omission_fits <- function(sets,kind,version) {
  total <- Reduce(sum_products,sets)
  first <- estimate_slopes(total,kind,version)
  estimate <- first$estimate
  conditions <- first$conditions
  matrix <- array(0,c(20,dim(estimate)),dimnames=c(list(c("full",autosomes)),dimnames(estimate)))
  matrix[1,,] <- estimate
  for (chr in autosomes) {
    if (is.null(sets[[chr]])) {
      matrix[chr,,] <- estimate
    } else {
      omitted <- Map("-",total,sets[[chr]])
      fit <- estimate_slopes(omitted,kind,version)
      matrix[chr,,] <- fit$estimate
      conditions <- pmax(conditions,fit$conditions)
    }
  }
  list(estimate=matrix,conditions=conditions)
}
