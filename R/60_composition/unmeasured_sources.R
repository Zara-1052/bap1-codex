# 60_composition/unmeasured_sources.R
# Compatibility bounds for a fraction of unmeasured DNA. These bounds
# allow a different unknown profile at every panel in each genotype.
# From research/R run   Rscript 60_composition/section_60p_unmeasured.R
source("60_composition/mixture_bounds.R")

# Append marker rows when requested. Only the marker intervals receive
# the stated allowance in pp. Each target interval remains unchanged.
constraints_for <- function(s,panels,marker_extra) {
  i <- match(panels,s$lab_target$panel)
  stopifnot(!anyNA(i))
  reference <- s$targets[i, ,drop = FALSE]
  measured <- s$lab_target[i,c("panel","control","mutant","lo","hi")]
  slack <- rep(0,length(i))
  if (!is.na(marker_extra)) {
    reference <- rbind(reference,s$markers)
    measured <- rbind(measured,s$lab_marker[names(measured)])
    slack <- c(slack,rep(marker_extra,nrow(s$markers)))
  }
  stopifnot(all(rownames(reference) == measured$panel))
  list(reference = reference,observed = measured,slack = slack)
}

# Unknown material of fraction f can contribute 0 to 100 f pp to any
# level. Eliminate these unknown levels algebraically. Feasibility needs
# the observed interval to intersect the widened range of possible changes.
least_missing <- function(reference,low,high,offset) {
  k <- ncol(reference)
  p <- 2L*k+2L
  mass <- matrix(0,2L,p)
  mass[1,seq_len(k)] <- 1
  mass[2,k+seq_len(k)] <- 1
  minimum <- -mass
  minimum[,p] <- -1
  difference <- cbind(-reference,reference,1,0)
  upper <- sweep(difference,2L,100*mass[1, ],"+")
  lower <- sweep(-difference,2L,100*mass[2, ],"+")
  lhs <- rbind(mass,minimum,upper,lower)
  rhs <- c(1,1,-1,-1,high+100,100-low)
  bounds <- cbind(c(rep(0,2*k),-offset,0),c(rep(1,2*k),offset,1))
  cost <- c(rep(0,p-1L),1)
  fit <- linear_minimum(cost,lhs,rhs,bounds)
  stopifnot(!is.null(fit))
  m <- 1-as.numeric(mass %*% fit$x)
  shift <- as.numeric(difference %*% fit$x)
  stopifnot(abs(max(m)-fit$minimum) < 1e-7,
            all(shift-100*m[1] <= high+1e-5),all(shift+100*m[2] >= low-1e-5))
  data.frame(required = fit$minimum,offset = fit$x[p-1L],ctrl_unseen = m[1],mut_unseen = m[2],
             ctrl_granule = fit$x[1],mut_granule = fit$x[k+1L])
}
