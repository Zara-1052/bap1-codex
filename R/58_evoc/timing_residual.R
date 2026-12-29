# 58_evoc/timing_residual.R
# One dyad at a time, allow a separate progression and a separate
# multiplier on the two gaps. The determinant is unchanged if the
# physical strand labels are exchanged on all three samples.
timing_residual <- function(y,n,mode,second_mean=NULL) {
  t <- y[,,,1]
  h <- y[,,,3]
  level <- (t[,,1]+t[,,2])/2
  gap_T <- t[,,1]-t[,,2]
  gap_H <- h[,,1]-h[,,2]
  early <- level[,1]
  control <- level[,2]
  mutant <- level[,3]
  # A mutant read can otherwise supply both factors in mean times
  # gap. Remove the shared call, or use the separate EM total.
  product <- function(gap,measurement) {
    if (mode=="other") return(gap[,3]*second_mean)
    observed <- gap[,3]*mutant
    if (mode=="raw") return(observed)
    stopifnot(mode=="corrected",min(n)>=2L)
    bias <- .5*(1-t[,3,])/(n[,3,]-1)
    observed-(bias[,1]*measurement[,3,1]-bias[,2]*measurement[,3,2])
  }
  mt <- product(gap_T,t)
  mh <- product(gap_H,h)
  first <- (mt-gap_T[,3]*early)*gap_H[,2]+(gap_T[,3]*control-mt)*gap_H[,1]
  second <- (mh-gap_H[,3]*early)*gap_T[,2]+(gap_H[,3]*control-mh)*gap_T[,1]
  if (mode=="raw") {
    interpolate <- function(g) (control-early)*g[,2]+(mutant-control)*(g[,2]-g[,1])
    stopifnot(max(abs((first-second)-(gap_T[,3]*interpolate(gap_H)-gap_H[,3]*interpolate(gap_T))))<1e-10)
  }
  cbind(first,second,delta=first-second)*100^3
}
