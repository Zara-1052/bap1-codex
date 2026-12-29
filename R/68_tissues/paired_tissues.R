# 68_tissues/paired_tissues.R
# Cerebellar nanopore and neuronal ACE share a site grid. The
# cortical age series is a separate measurement with no strand term.
source("68_tissues/li_trajectory.R")
tissue_names <- c("CBM2_H","CBM3_H","nanopore_H","ACE_H","ACE_minus_nanopore_H",
  "ACE_depth","nanopore_depth","nanopore_T","ESC_H","TKO_H","Li_P0","Li_P39","Li_change")
tissue_predictors <- c(predictors,"shifted_TM")
# Calculate the two sides directly from pooled counts. Where ESC
# coverage was not required, its two slots are structural zeros and
# are excluded from all summary tables.
tissue_measurements <- function(d,ace,i,li,roles,esc) {
  raw <- mouse_counts(d$raw[i,,,,drop=FALSE])
  depth <- raw[,,,1]+raw[,,,2]+raw[,,,3]
  h <- 100*raw[,,,1]/depth
  t <- (raw[,,,1]+raw[,,,2])/depth
  count <- ace[i,,,1]
  n <- ace[i,,,2]
  stopifnot(min(depth)>=10,min(n[,"WT.Neuron",])>=5)
  if (esc) stopifnot(min(n)>=5)
  v <- 100*ratio_or_zero(count,n)
  if (!esc) v[,c("WT.ESC","TetTKO.ESC"),] <- 0
  side <- function(j) {
    ont <- (h[,1,j]+h[,2,j])/2
    neuron <- v[,"WT.Neuron",j]
    result <- cbind(h[,1,j],h[,2,j],ont,neuron,neuron-ont,n[,"WT.Neuron",j],
         (depth[,1,j]+depth[,2,j])/2,100*(t[,1,j]+t[,2,j])/2,v[,"WT.ESC",j],v[,"TetTKO.ESC",j])
    colnames(result) <- tissue_names[1:10]
    result
  }
  plus <- side(1L)
  minus <- side(2L)
  p0 <- li_mean(li[i,,drop=FALSE],roles$held0)
  p39 <- li_mean(li[i,,drop=FALSE],roles$held39)
  y <- cbind((plus+minus)/2,Li_P0=p0,Li_P39=p39,Li_change=p39-p0)
  gap <- cbind(plus-minus,Li_P0=0,Li_P39=0,Li_change=0)
  list(dyad=y,strand=gap)
}
# The last row stores weighted outcome sums and total mass. Use a
# fixed effect per tile for CpGs and no intercept for strand differences.
tissue_products <- function(x,y,region,kind) {
  fit <- local_design(x,region,kind)
  xx <- fit$xx
  xy <- crossprod(fit$wx,y)
  result <- rbind(cbind(xx,xy,weight=0),
         level=c(rep(0,ncol(x)),as.vector(crossprod(fit$weight,y)),sum(fit$weight)))
  stopifnot(all(is.finite(result)),abs(result["level","weight"]-length(fit$n))<1e-6)
  result
}
