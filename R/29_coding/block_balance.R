# 29_coding/block_balance.R
# Each gene contributes one chosen pair of positions. A balanced
# assignment gives near and far orientations half the mass each.
source("29_coding/block_measurements.R")
load_blocks <- function(policy) {
  path <- file.path(within_out,paste0("profiles_",study_stage,"_",policy,".rds"))
  readRDS(path)
}

# Square the original measurements before subtracting between blocks.
# Indicator variables and coverage in bases enter linearly.
features <- function(d,fields,control=NULL) {
  x <- as.data.frame(d)[fields]
  x[] <- lapply(x,as.numeric)
  if (!is.null(control)) x$held_control <- control
  for (name in setdiff(names(x),c("first","last","bp","unresolved")))
    x[[paste0(name,"_sq")]] <- x[[name]]^2
  as.matrix(x)
}

# For a high-low difference, reverse the sign when the chosen high
# position lies farther from the promoter. Regress orientation on
# these near-minus-far variables. Matching orientations in this way
# cancels the weighted high-minus-low covariate differences.
orientation_fit <- function(d,pair,x,uniform=FALSE,require40=FALSE) {
  h <- pair$h
  l <- pair$l
  nearer <- h<l
  if (uniform) {
    weight <- rep(1/length(h),length(h))
    maximum <- 0
    selected <- character()
  } else {
    if (require40 && min(sum(nearer),sum(!nearer))<40L)
      balance_failure("fewer than 40 in one orientation")
    signed <- x[pmin(h,l),,drop=FALSE]-x[pmax(h,l),,drop=FALSE]
    fit <- overlap_weights(nearer,signed)
    weight <- (fit$high+fit$low)/2
    selected <- fit$kept
    maximum <- if (ncol(signed)) max(abs(fit$balance$weighted_smd)) else 0
    stopifnot(abs(sum(weight[nearer])-.5)<1e-8)
    if (ncol(signed)) {
      sd <- sqrt(colMeans(sweep(signed,2L,colMeans(signed))^2))
      difference <- x[h,,drop=FALSE]-x[l,,drop=FALSE]
      stopifnot(max(abs(as.numeric(crossprod(weight,difference))/(sd+1e-8)))<1e-5)
    }
  }
  ess <- 1/sum(weight^2)
  if (ess<100L) balance_failure("effective sample size below 100 genes")
  stopifnot(abs(sum(weight)-1)<1e-9,!any(h %in% l),all(d$id[h]==d$id[l]))
  list(weight=weight,ess=ess,maximum=maximum,kept=selected)
}

# Place both members back on the original block grid. A block can
# receive high and low mass across splits but never within one split.
block_masses <- function(d,pair,w) {
  a <- matrix(0,nrow(d),2L,dimnames=list(NULL,c("high","low")))
  a[pair$h,1L] <- w
  a[pair$l,2L] <- w
  stopifnot(max(abs(colSums(a)-1))<1e-9)
  a
}

# Compact nonzero entries identify the analysis population. Save
# a stable block ID rather than an index into a filtered view.
arm_table <- function(d,w) {
  index <- which(rowSums(w)>0)
  tab <- data.table(id=d$id[index],high=w[index,1L],low=w[index,2L],block=d$block[index])
  stopifnot(all(abs(tab[,sum(high-low),by=id]$V1)<1e-9))
  tab
}
