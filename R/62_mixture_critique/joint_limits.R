# 62_mixture_critique/joint_limits.R
# Fit either two original arms or four disjoint subsets. Missing DNA can
# have any percentage in each subset. Only its fraction must be shared.

joint_missing <- function(m,delta,cap,error,side,offset) {
  k <- nrow(m)
  basis <- diag(3L*k+2L)
  c0 <- basis[seq_len(k),]
  m0 <- basis[k+seq_len(k),]
  shared <- basis[2L*k+seq_len(k),]
  peak <- basis[3L*k+1L,]
  bias <- basis[3L*k+2L,]
  a <- colSums(c0)
  b <- colSums(m0)
  # Weights in the measured classes sum to at most 1. Their overlap
  # bounds total variation. Every unassigned portion is charged separately.
  A <- rbind(a,b,-a-peak,-b-peak,-colSums(shared),shared-c0,shared-m0)
  rhs <- c(1,1,-1,-1,cap-1,rep(0,2*k))
  if (side!="either") {
    A <- rbind(A,if (side=="mut") -a else -b)
    rhs <- c(rhs,-1)
  }
  # Let r and s be the residual control and mutant mass. The unexplained
  # effect can be anywhere from -100r to +100s in each individual subset.
  contribution <- sweep(t(m)%*%(m0-c0),2,bias,"+")
  for (j in seq_along(delta)) {
    A <- rbind(A,contribution[j,]+100*a,-contribution[j,]+100*b)
    rhs <- c(rhs,100+delta[j]+error,100-delta[j]+error)
  }
  bounds <- cbind(c(rep(0,3*k+1L),-offset),c(rep(1,3*k+1L),offset))
  optimum <- minimum_fraction(peak,A,rhs,bounds)
  if (is.null(optimum)) return(data.frame(compatible=FALSE))
  x <- optimum$x
  ctrl <- as.numeric(c0%*%x)
  mut <- as.numeric(m0%*%x)
  tv <- 1-sum(pmin(ctrl,mut))
  residual <- delta-as.numeric(contribution%*%x)
  stopifnot(tv<=cap+1e-8,max(residual)<=100*(1-sum(mut))+error+1e-6,
            min(residual)>= -100*(1-sum(ctrl))-error-1e-6)
  result <- data.frame(compatible=TRUE,least_missing=optimum$minimum,tv=tv,
                       ctrl_unknown=1-sum(ctrl),mut_unknown=1-sum(mut),offset=tail(x,1))
  result[paste0("ctrl_",seven)] <- as.list(ctrl)
  result[paste0("mut_",seven)] <- as.list(mut)
  result
}

# Each per-arm mean has a measured lower bound and a fraction whose
# unobserved values may vary around the measured center. The same class
# cannot use opposite imputations in the two genotypes.
support_envelope <- function(lower,missing,model) {
  center <- lower/(1-missing)
  stopifnot(all(missing<1))
  function(error) {
    low <- lower+missing*pmax(center-error,0)
    high <- lower+missing*pmin(center+error,100)
    possible <- outer(high[,1]-low[,2],low[,1]-high[,2],"-")
    diag(possible) <- 0
    if (model=="any") max(possible) else max(possible["Granule",])
  }
}
row_span <- function(d) do.call(pmax,as.data.frame(d))-do.call(pmin,as.data.frame(d))
