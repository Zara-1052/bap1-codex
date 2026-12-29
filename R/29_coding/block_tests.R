# 29_coding/block_tests.R
# Compare high and low positions within a library before estimating
# the genotype difference. Preserve the same selected blocks for all
# replicates, including the held-out samples where appropriate.
source("29_coding/block_balance.R")
source("29_polycomb/regional_effects.R")

# Adjust for collection (birth group in the six-pair H3K36 assay)
# and sex only if it adds a new estimable direction. No replicate
# number appears in this uncertainty model.
library_design <- function(s) {
  dates <- sort(unique(as.character(s$collection)))
  x <- 1*outer(as.character(s$collection),dates,"==")
  colnames(x) <- dates
  alternative <- cbind(x,sex=as.integer(s$sex==s$sex[1L]))
  if (qr(alternative)$rank>qr(x)$rank) x <- alternative
  x <- cbind(x,comparison=as.integer(s$condition!=s$condition[1L]))
  rownames(x) <- s$key
  stopifnot(qr(x)$rank==ncol(x),nrow(x)>ncol(x))
  x
}

block_effect <- function(y,s,chrom,draws,w,scale,pseudo) {
  high <- w[,1L]
  low <- w[,2L]
  result <- population_contrast(y,high,low,chrom,draws,scale,pseudo)
  v <- result$value
  high_signal <- as.numeric(crossprod(high,y))
  low_signal <- as.numeric(crossprod(low,y))
  check <- if (scale=="ratio") log2(high_signal/low_signal) else
    as.numeric(crossprod(high-low,log2(pseudo+y)))
  stopifnot(all(is.finite(result$boot)),max(abs(v-check))<1e-8)
  n <- length(v)%/%2L
  first <- v[seq_len(n)]
  second <- v[n+seq_len(n)]
  X <- library_design(s)
  fit <- lm.fit(X,v)
  estimate <- mean(second-first)
  stopifnot(abs(estimate-tail(fit$coefficients,1))<1e-8)
  variance <- solve(crossprod(X))[ncol(X),ncol(X)]*sum(fit$residuals^2)/fit$df.residual
  stopifnot(variance>0)
  interval <- qt(.975,fit$df.residual)*sqrt(variance)
  unpaired <- welch_limits(list(first,second),c(-1,1))
  genome <- group_change(result$boot)
  bounds <- probability_limits(genome)
  row <- data.table(estimate,variance,df=as.numeric(fit$df.residual),low=estimate-interval,
    high=estimate+interval,unpaired_low=unpaired[1],unpaired_high=unpaired[2],
    chr_low=bounds[1],chr_high=bounds[2],first=mean(first),second=mean(second),
    n_per_condition=n,cross_min=min(second)-max(first),cross_max=max(second)-min(first))
  values <- data.table(condition=s$condition,collection=as.character(s$collection),sex=s$sex,
                       high_signal,low_signal,log_contrast=v)
  values[,key:=s$key]
  list(row=row,genome=genome,samples=values,groups=list(first,second),design=X)
}

# Ages use disjoint animals. Add the sampling variances. In each
# genome resample subtract the two estimated effects on the same
# chromosome draw so that regional covariance is preserved.
age_difference <- function(early,adult) {
  a <- early$row
  b <- adult$row
  estimate <- b$estimate-a$estimate
  variance <- a$variance+b$variance
  df <- variance^2/(a$variance^2/a$df+b$variance^2/b$df)
  interval <- qt(.975,df)*sqrt(variance)
  unpaired <- welch_limits(c(early$groups,adult$groups),c(1,-1,-1,1))
  bounds <- probability_limits(adult$genome-early$genome)
  data.table(estimate,variance,df,low=estimate-interval,high=estimate+interval,
             unpaired_low=unpaired[1],unpaired_high=unpaired[2],chr_low=bounds[1],
             chr_high=bounds[2],first=a$estimate,second=b$estimate)
}

# Select the exact columns of each independent readout. When the
# same mark determined selection, a pooled weight has no independent
# readout of that mark. A baseline half reserves its complement.
measure_pair <- function(data,spec,draws) {
  tag <- spec$tag
  d <- data$blocks
  j <- match(spec$weights$block,d$block)
  stopifnot(!anyNA(j),identical(d$id[j],spec$weights$id))
  weights <- matrix(0,nrow(d),2L)
  weights[j,] <- as.matrix(spec$weights[,.(high,low)])
  terms <- names(data$signal)
  if ("driver" %in% names(tag)) terms <- setdiff(terms,tag$driver)
  if (tag$nomination=="mean") terms <- setdiff(terms,"me1")
  records <- samples <- designs <- list()
  for (scale in c("ratio","meanlog")) {
    answers <- list()
    for (mark in terms) {
      columns <- seq_len(ncol(data$signal[[mark]]))
      if (mark=="me1" && tag$nomination %in% names(halves))
        columns <- halves[[opposite[[tag$nomination]]]]
      if (mark %in% c("early","adult") && tag$baseline %in% names(halves))
        columns <- halves[[opposite[[tag$baseline]]]]
      s <- data$samples[[mark]][columns]
      y <- data$signal[[mark]][,columns,drop=FALSE]
      stopifnot(identical(colnames(y),s$key))
      fit <- block_effect(y,s,d$chrom,draws,weights,scale,if (mark=="k36") 1 else .025)
      id <- paste(scale,mark)
      answers[[mark]] <- fit
      records[[id]] <- cbind(tag,measure=scale,readout=mark,fit$row)
      samples[[id]] <- cbind(tag,measure=scale,readout=mark,fit$samples)
      designs[[id]] <- fit$design
    }
    age <- age_difference(answers$early,answers$adult)
    records[[paste(scale,"age")]] <- cbind(tag,measure=scale,readout="adult_minus_early",age)
  }
  list(effects=rbindlist(records,fill=TRUE),samples=rbindlist(samples),design=designs)
}
