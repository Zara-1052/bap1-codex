# 61_state_mixture/explicit_mixtures.R
# Search actual pairs of normal-state weights. A failed local optimization
# is weaker evidence than the certificate for an impossible outer fit in 61v.
witness_data <- function(arm,profiles,inputs,matched) {
  d <- profiles[[paste0(arm,"/states")]]
  more <- paired_data(inputs,matched,specification(train=arm),state_names)
  extra <- startsWith(rownames(more$lab),"matched/")
  profile <- rbind(d$profile,more$profile[extra,])
  lab <- rbind(d$lab,more$lab[extra,])
  raw <- primary_pairs[1:3]
  tests <- c(marker_ratios(),d$pairs,raw,lapply(raw,function(p) paste0("matched/",p)))
  a <- vapply(tests,"[[","",1L)
  b <- vapply(tests,"[[","",2L)
  z <- linearized(lab)
  observed <- constraint_effect(z[a,]-z[b,])
  list(a=profile[a,],b=profile[b,],first=a,second=b,profile=profile,lab=lab,observed=observed)
}

# Preserve the original row-major BLAS reduction in the constrained search.
# The four means are positive under every tested normal composition.
weighted_mean <- function(a,w) array_from_file(np_lp$matmul(np_lp$ascontiguousarray(a),array(w)))
ratio_derivative <- function(x,a,b) {
  n <- ncol(a)
  ctrl <- x[seq_len(n)]
  mut <- x[n+seq_len(n)]
  ac <- weighted_mean(a,ctrl)
  am <- weighted_mean(a,mut)
  bc <- weighted_mean(b,ctrl)
  bm <- weighted_mean(b,mut)
  stopifnot(min(ac,am,bc,bm)>0)
  log_ratio <- function(u,v) array_from_file(np_lp$log2(array(u/v)))
  prediction <- log_ratio(am,bm)-log_ratio(ac,bc)
  derivative <- cbind(b/bc-a/ac,a/am-b/bm)/log(2)
  list(ratio=prediction,gradient=derivative)
}

# The first two blocks hold normalized control and mutant weights.
# The last coordinate is the maximum absolute standardized residual.
search_mixtures <- function(a,b,observed,baseline,restricted) {
  k <- ncol(a)
  index <- seq_len(k)
  unit <- rep(1,k)
  zero <- rep(0,k)
  mature <- state_indicator(state_names,"P63mat")
  earlier <- state_indicator(state_names,"earlier")
  sums <- rbind(c(unit,zero,0),c(zero,unit,0))
  extra <- if (restricted) rbind(c(mature,zero,0),c(-earlier,zero,0)) else matrix(numeric(),0,2*k+1L)
  threshold <- if (restricted) c(.70,-.02) else numeric()
  effect <- observed$effect
  se <- observed$se
  cost <- function(value) {
    x <- as.vector(reticulate::py_to_r(value))
    reticulate::tuple(x[length(x)],array(c(zero,zero,1)))
  }
  constraint <- function(value) {
    x <- as.vector(reticulate::py_to_r(value))
    y <- ratio_derivative(x,a,b)$ratio
    u <- (y-effect)/se
    bound <- x[length(x)]
    c(bound+u,bound-u,weighted_mean(extra,x)-threshold)
  }
  derivative <- function(value) {
    x <- as.vector(reticulate::py_to_r(value))
    g <- ratio_derivative(x,a,b)$gradient/se
    rbind(cbind(g,1),cbind(-g,1),extra)
  }
  constraints <- list(
    reticulate::dict(type="eq",fun=function(value) weighted_mean(sums,as.vector(reticulate::py_to_r(value)))-1,
                      jac=function(value) sums),
    reticulate::dict(type="ineq",fun=constraint,jac=derivative))
  initial <- unname(c(baseline,baseline,1.1*max(abs(effect/se))))
  limits <- cbind(0,c(unit,unit,Inf))
  fit <- solver$minimize(cost,initial,method="SLSQP",jac=TRUE,bounds=limits,constraints=constraints,
    options=reticulate::dict(maxiter=500L,ftol=1e-9))

  # Enforce unit totals and evaluate a direct product ratio independently.
  # A successful solver exit alone is insufficient to claim compatibility.
  x <- pmax(0,array_from_file(fit$x)[seq_len(2L*k)])
  normalize <- function(y) {
    total <- reticulate::py_to_r(np_lp$sum(array(y)))
    stopifnot(abs(total-1)<1e-6)
    y/total
  }
  ctrl <- normalize(x[index])
  mut <- normalize(x[k+index])
  if (restricted) stopifnot(ctrl[1]>=.7-1e-7,sum(earlier*ctrl)<=.02+1e-7)
  ratio <- (weighted_mean(a,mut)*weighted_mean(b,ctrl))/(weighted_mean(a,ctrl)*weighted_mean(b,mut))
  check <- array_from_file(np_lp$log2(array(ratio)))
  score <- max(abs((check-effect)/se))
  list(status=reticulate::py_to_r(fit$status),message=reticulate::py_to_r(fit$message),
       iterations=reticulate::py_to_r(fit$nit),ctrl=ctrl,mut=mut,score=score)
}
