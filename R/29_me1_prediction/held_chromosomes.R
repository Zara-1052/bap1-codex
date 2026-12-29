# 29_me1_prediction/held_chromosomes.R
# Center within a gene only for the block question. All blocks
# of that gene belong to the same chromosome and training fold.
source("29_me1_prediction/model_terms.R")
fold_matrix <- function(d,fields,within) {
  x <- vapply(fields,function(field)as.numeric(d[[field]]),numeric(nrow(d)))
  bad <- which(!is.finite(x),arr.ind=TRUE)
  if (nrow(bad)) stop("Check ",d$id[bad[1L,1L]]," ",fields[bad[1L,2L]])
  if (within) {
    group <- match(d$id,unique(d$id))
    count <- tabulate(group)
    means <- rowsum(x,group,reorder=FALSE)/count
    x <- x-means[group,,drop=FALSE]
    stopifnot(max(abs(rowsum(x,group,reorder=FALSE)/count))<1e-9)
  }
  x
}
# Standardize using training rows and the training mean weight
# only. Return coefficients in original units, with intercept
# and training response mean separated for the null comparison.
training_fit <- function(x,y,w) {
  weights <- w/sum(w)
  mean_x <- as.numeric(crossprod(weights,x))
  mean_y <- sum(weights*y)
  centered <- sweep(x,2L,mean_x,"-")
  scale <- sqrt(colSums(centered^2*weights))
  if (min(scale)<1e-12) stop("Constant training term ",colnames(x)[which.min(scale)])
  design <- sweep(centered,2L,scale,"/")
  fit <- lm.fit(design*sqrt(weights),(y-mean_y)*sqrt(weights),tol=1e-12)
  stopifnot(fit$rank==ncol(design))
  slope <- fit$coefficients/scale
  list(slope=slope,intercept=mean_y-sum(mean_x*slope),mean=mean_y)
}
# One row per feature. The delete-chromosome t interval measures
# sensitivity to large genomic omissions in the complete fit.
held_prediction <- function(x,y,w,chrom,autosomes) {
  predicted <- null <- rep(NA_real_,length(y))
  omitted <- matrix(NA_real_,length(autosomes),ncol(x),dimnames=list(autosomes,colnames(x)))
  intercept <- numeric(length(autosomes))
  for (i in seq_along(autosomes)) {
    test <- chrom==autosomes[i]
    train <- !test
    fit <- training_fit(x[train,,drop=FALSE],y[train],w[train])
    predicted[test] <- as.vector(x[test,,drop=FALSE]%*%fit$slope)+fit$intercept
    null[test] <- fit$mean
    omitted[i,] <- fit$slope
    intercept[i] <- fit$intercept
  }
  stopifnot(all(is.finite(predicted+null)))
  complete <- training_fit(x,y,w)
  k <- length(autosomes)
  delta <- sweep(omitted,2L,colMeans(omitted),"-")
  width <- qt(.975,k-1L)*sqrt((k-1L)/k*colSums(delta^2))
  effect <- complete$slope
  terms <- data.table(feature=names(effect),coefficient=effect,low=effect-width,high=effect+width,
                 min_fold=apply(omitted,2L,min),max_fold=apply(omitted,2L,max))
  list(predicted=predicted,null=null,terms=terms,omitted=omitted,intercept=intercept)
}
weighted_errors <- function(y,estimate,w,chrom,autosomes) {
  scores <- rowsum(w*(y-estimate)^2,chrom,reorder=FALSE)
  as.vector(scores[autosomes,1L])
}
quality <- function(error,baseline,draws) {
  total <- sum(baseline)
  score <- 1-sum(error)/total
  simulated <- 1-as.vector(draws%*%error)/as.vector(draws%*%baseline)
  stopifnot(all(is.finite(simulated)))
  interval <- quantile(simulated,c(.025,.975),names=FALSE)
  data.table(Q2=score,chr_lo=interval[1L],chr_hi=interval[2L],rmse=sqrt(sum(error)),sd0=sqrt(total))
}
prediction_data <- function(phase,scope_name,genes,blocks,roster) {
  membership <- roster[scope==scope_name]
  within <- scope_name %in% block_scopes
  if (within) {
    d <- blocks[membership$row]
    stopifnot(all(d$block==membership$block))
    d[,ln_clean:=log(bp)]
    d[,c("first","last"):=list(as.numeric(ordinal==1L),as.numeric(ordinal==n_full))]
  } else d <- genes[membership$row]
  stopifnot(identical(d$id,membership$id),identical(d$chrom,membership$chrom),
            abs(sum(membership$weight)-1)<1e-10)
  list(d=d,within=within,w=membership$weight)
}
