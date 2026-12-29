# 23_active_domains/run_models.R
# Alternatives used by the separate H3K27me3 matching review.

# Replace the segment-level half-count at the median depth with one
# fragment at the mean depth. Equal library weight still applies to CPM.
run_offset <- function(names,depth) 1e6/mean(depth[names])
run_shift <- function(counts,depth,mut,ctrl) {
  p <- run_offset(c(mut,ctrl),depth)
  log2((mean_cpm(counts,depth,mut)+p)/(mean_cpm(counts,depth,ctrl)+p))
}
run_features <- function(u,counts,depth,meta,p) {
  pair <- paired_ids(meta,p)
  choose <- function(mark,group) assay_ids(meta,mark,"adult",group,pair$date)
  level <- function(names) log2((mean_cpm(counts,depth,names)+run_offset(names,depth)) /
                                 (u$n_bins/sum(u$n_bins)*1e6))
  ac_ctrl <- choose("H3K27ac","ctrl")
  ub_ctrl <- choose("H2AK119ub","ctrl")
  cbind(u,data.table(width=log2(u$n_bins*50),ac_lvl=level(ac_ctrl),ub_lvl=level(ub_ctrl),
                     ac_chg=run_shift(counts,depth,choose("H3K27ac","mut"),ac_ctrl),
                     ub_chg=run_shift(counts,depth,choose("H2AK119ub","mut"),ub_ctrl),
                     me3_p12=level(assay_ids(meta,"H3K27me3","P12","ctrl")),
                     me3_adult_other=level(choose("H3K27me3","ctrl")),
                     ov_up=as.numeric(u$ovl==1L),ov_inv=as.numeric(u$ovl==3L),ov_down=as.numeric(u$ovl==2L),
                     ctrl=counts[,pair$ctrl],mut=counts[,pair$mut],
                     depth_ctrl=depth[pair$ctrl],depth_mut=depth[pair$mut]))
}

# Coarsen different fields by different numbers of quantiles. Compute
# strata on focal territory before evaluating comparator support.
stratified_response <- function(d,focal,other,definition) {
  code <- integer(nrow(d))
  q <- d$n_bins
  for (name in names(definition)) {
    k <- definition[[name]]
    x <- d[[name]]
    cuts <- territory_cutoffs(x[focal],q[focal],k)
    code <- code*k+findInterval(x,cuts)
  }
  mass <- function(ids) {
    totals <- rowsum(matrix(q[ids],ncol=1L),code[ids])
    z <- numeric(prod(definition))
    z[as.integer(rownames(totals))+1L] <- totals[,1L]
    z
  }
  left <- mass(focal)
  right <- mass(other)
  used <- focal[right[code[focal]+1L]>0L]
  index <- code[other]+1L
  multiplier <- left[index] / right[index]
  w <- multiplier*q[other]
  excess <- pair_response(d,used)-pair_response(d,other,multiplier)
  data.table(excess=excess,kept=sum(q[used])/sum(q[focal]),n_strata=sum(left>0 & right>0),
             ess_comp=effective_n(w),ub_chg_treated=weighted.mean(d$ub_chg[used],q[used]),
             ub_chg_comp=weighted.mean(d$ub_chg[other],w),ac_chg_treated=weighted.mean(d$ac_chg[used],q[used]),
             ac_chg_comp=weighted.mean(d$ac_chg[other],w))
}

# A four-column unconstrained natural cubic spline includes the constant
# function. Use the original two internal knots on distinct values. An
# intercept plus the three remaining columns spans the identical space.
# The archived finite-sample adjustment counted all four columns per spline.
spline_response <- function(data,linear,spline) {
  x <- data[mut+ctrl>0]
  basis <- lapply(spline,function(name) {
    values <- x[[name]]
    knots <- quantile(unique(values),c(1/3,2/3),type=7L,names=FALSE)
    splines::ns(values,knots=knots,Boundary.knots=range(values),intercept=FALSE)
  })
  design <- cbind(intercept=1,do.call(cbind,basis),as.matrix(x[,..linear]))
  y <- cbind(x$mut,x$ctrl)
  offset <- log(x$depth_mut/x$depth_ctrl)
  fitted <- glm.fit(design,y,family=binomial(),offset=offset,control=glm.control(epsilon=1e-12,maxit=100L))
  stopifnot(fitted$converged, fitted$rank==ncol(design))
  pred <- fitted$fitted.values
  total <- x$mut+x$ctrl
  bread <- solve(crossprod(design*sqrt(total*pred*(1-pred))))
  influence <- rowsum(design*(x$mut-total*pred),x$chrom)
  n <- nrow(design)
  clusters <- nrow(influence)
  scale <- clusters/(clusters-1) * (n-1)/(n-ncol(design)-length(spline))
  vcov <- scale * bread %*% crossprod(influence) %*% bread
  data.table(term=linear,coef_log2=fitted$coefficients[linear]/log(2),
             se_log2=sqrt(diag(vcov)[linear])/log(2),n_units=n)
}

# A separate L-BFGS-B check uses the run definition with first and
# second moments. Keep its final moment gap alongside the effect.
run_entropy <- function(d,focal,other,fields) {
  design <- moment_matrix(d,fields,fields)
  q <- d$n_bins
  center <- weighted_moments(design[focal,,drop=FALSE],q[focal])
  comparator <- design[other,,drop=FALSE]
  mean <- colMeans(comparator)
  x <- sweep(comparator,2L,mean)
  sd <- sqrt(colMeans(x^2))
  sd[sd==0] <- 1
  gap <- sweep(sweep(x,2L,sd,"/"),2L,(center-mean)/sd)
  initial <- log(q[other])
  objective <- function(lambda) {
    z <- initial+as.vector(gap%*%lambda)
    max(z)+log(sum(exp(z-max(z))))
  }
  mass <- function(lambda) {
    z <- initial+as.vector(gap%*%lambda)
    v <- exp(z-max(z))
    v/sum(v)
  }
  score <- function(lambda) as.vector(crossprod(mass(lambda),gap))
  result <- optim(numeric(ncol(gap)),objective,score,method="L-BFGS-B",
                  control=list(maxit=5000L,pgtol=1e-10,lmm=10L))
  w <- mass(result$par)
  data.table(raw=pair_response(d,focal)-pair_response(d,other),
             adj=pair_response(d,focal)-pair_response(d,other,w/q[other]),kept=1,
             gap=max(abs(score(result$par))),ess=effective_n(w),ub_chg_comp=sum(w*d$ub_chg[other]))
}
