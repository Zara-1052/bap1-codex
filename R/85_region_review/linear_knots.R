# 85_region_review/linear_knots.R
# Continuous piecewise-linear models. Compute all knot positions
# in training data, never from the chromosome being predicted.
source("85_region_review/standardized_ridge.R")
curve_outcomes <- c("F_T","F_share","F_H","F_M")
knot_percent <- c(1,5,25,50,75,95,99)
exposure_fields <- c("emseq_CAC","all_CAC_diff")
curve_design <- function(data,exposure,terms,knots) {
  v <- data[[exposure]]
  main <- if (length(terms)) as.matrix(data[terms]) else matrix(numeric(),nrow(data),0L)
  excess <- vapply(knots,function(k) pmax(v-k,0),numeric(nrow(data)))
  colnames(excess) <- paste0("above_",knot_percent)
  cbind(main,exposure=v,excess)
}
# Intercept, scaling and SVD are computed on training rows. Retain
# nonzero singular directions above the default dimension-scaled
# machine precision cutoff. No ridge penalty enters this fit.
fit_curve <- function(x,y,training) {
  raw <- x[training,,drop=FALSE]
  y0 <- colMeans(y[training,,drop=FALSE])
  if (!ncol(raw)) return(list(y0=y0,width=0L,rank=0L))
  center <- colMeans(raw)
  xc <- sweep(raw,2L,center)
  scale <- sqrt(colMeans(xc^2))
  scale[scale==0] <- 1
  standardized <- sweep(xc,2L,scale,"/")
  yc <- sweep(y[training,,drop=FALSE],2L,y0)
  decomposition <- svd(standardized)
  active <- decomposition$d>max(dim(standardized))*.Machine$double.eps*max(decomposition$d)
  rhs <- crossprod(decomposition$u[,active,drop=FALSE],yc)
  beta <- decomposition$v[,active,drop=FALSE]%*%(rhs/decomposition$d[active])
  list(y0=y0,width=ncol(raw),rank=sum(active),center=center,scale=scale,beta=beta)
}
curve_forecast <- function(fit,x) {
  if (!fit$width) return(matrix(fit$y0,nrow(x),length(fit$y0),byrow=TRUE))
  held <- x[,seq_len(fit$width),drop=FALSE]
  z <- sweep(sweep(held,2L,fit$center),2L,fit$scale,"/")
  sweep(z%*%fit$beta,2L,fit$y0,"+")
}

# Evaluate the same four outcomes jointly. Supply a constant-only
# starting prediction for the unadjusted comparison.
test_chromosome <- function(d,y,chr,exposure,control) {
  held <- d$chrom==chr
  knots <- quantile(d[[exposure]][!held],knot_percent/100,type=7,names=FALSE)
  stopifnot(all(diff(knots)>0))
  x <- curve_design(d,exposure,control,knots)
  widths <- c(base=length(control),linear=length(control)+1L,curve=ncol(x))
  models <- lapply(widths,function(width) fit_curve(x[,seq_len(width),drop=FALSE],y,!held))
  losses <- lapply(models,function(f) {
    p <- curve_forecast(f,x[held,,drop=FALSE])
    colSums((y[held,,drop=FALSE]-p)^2)
  })
  sst <- colSums(sweep(y[held,,drop=FALSE],2L,colMeans(y))^2)
  block <- data.frame(outcome=colnames(y),test_chrom=chr,sst,base_sse=losses$base,
            linear_sse=losses$linear,curve_sse=losses$curve,row.names=NULL)
  list(block=block,models=models,knots=knots)
}
