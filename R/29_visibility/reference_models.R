# 29_visibility/reference_models.R
# Fit a mutant-minus-control contrast to individual library values
# and optionally retain its whole-chromosome distribution. Use
# collection and estimable sex covariates, without inferred pairing.
source("29_coding/gene_influence.R")
source("29_visibility/fragment_visibility.R")
reference_fit <- function(value,meta,boot=NULL) {
  x <- library_design(meta)
  n <- length(value)%/%2L
  stopifnot(identical(meta$condition,rep(c("ctrl","mut"),each=n)))
  ctrl <- value[seq_len(n)]
  mut <- value[n+seq_len(n)]
  fit <- lm.fit(x,value)
  estimate <- mean(mut-ctrl)
  stopifnot(abs(estimate-tail(fit$coefficients,1L))<1e-8)
  variance <- solve(crossprod(x))[ncol(x),ncol(x)]*sum(fit$residuals^2)/fit$df.residual
  stopifnot(variance>0)
  df <- as.numeric(fit$df.residual)
  width <- qt(.975,df)*sqrt(variance)
  row <- data.table(estimate,variance,df,low=estimate-width,high=estimate+width,
                    chr_low=NA_real_,chr_high=NA_real_)
  genome <- NULL
  if (!is.null(boot)) {
    stopifnot(ncol(boot)==length(value),all(is.finite(boot)))
    genome <- group_change(boot)
    bounds <- probability_limits(genome)
    unpaired <- welch_limits(list(ctrl,mut),c(-1,1))
    row[,c("chr_low","chr_high","unpaired_low","unpaired_high","first","second"):=
        list(bounds[1],bounds[2],unpaired[1],unpaired[2],mean(ctrl),mean(mut))]
  }
  list(row=row,genome=genome,groups=list(ctrl,mut),design=x)
}
# In the repeated-depth comparison, each library contributes one
# mean over trials and has no accompanying chromosome resamples.
reference_age <- function(early,adult) {
  if (!is.null(early$genome)) return(age_difference(early,adult))
  stopifnot(is.null(adult$genome))
  a <- early$row
  b <- adult$row
  estimate <- b$estimate-a$estimate
  variance <- a$variance+b$variance
  df <- variance^2/(a$variance^2/a$df+b$variance^2/b$df)
  half <- qt(.975,df)*sqrt(variance)
  data.table(estimate,variance,df,low=estimate-half,high=estimate+half,
             chr_low=NA_real_,chr_high=NA_real_)
}
profile_difference <- function(a,b) {
  boot <- if (is.null(a$boot) || is.null(b$boot)) NULL else a$boot-b$boot
  list(value=a$value-b$value,boot=boot)
}
