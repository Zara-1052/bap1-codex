# 68_tissues/endpoint_effects.R
# Balance the age classes on the late screening measurement, not the
# observed H response. Work from the saved five-point groups.
source("68_tissues/endpoint_windows.R")
endpoint_fit <- function(values,kind) {
  n <- values[1]
  stopifnot(n>0)
  state <- setNames(values[3:6]/n,endpoint_states)
  block <- if (kind=="dyad") values[7:77] else values[78:148]
  mean <- setNames(block[1:5]/n,paste0("mean_",endpoint_responses))
  matrix <- matrix(block[-(1:5)],nrow=6,byrow=TRUE,
        dimnames=list(endpoint_features,c(endpoint_features,endpoint_responses)))
  terms <- if (kind=="strand") endpoint_features[1:4] else endpoint_features
  gram <- matrix[terms,terms]
  if (kappa(gram,exact=TRUE)>=1e4) stop("Ill-conditioned endpoint fit in ",kind)
  coefficients <- solve(gram,matrix[terms,endpoint_responses])
  c(state,mean,setNames(coefficients["TM",],paste0("TM_",endpoint_responses)),
                 setNames(coefficients["A",],paste0("A_",endpoint_responses)))
}
# Return one matrix of 148 sufficient statistics for each late band.
# With one band (100 points), each arm is proportionately scaled but
# retains its own internal site distribution.
combine_bands <- function(totals,arm,width) {
  band <- (0:19*5)%/%width
  rowsum(totals[arm,,],band,reorder=FALSE)
}
balance_band <- function(x,common) {
  count <- x[,1]
  w <- ratio_or_zero(common,count)
  support <- w>0
  total <- colSums(w*x)
  stopifnot(abs(total[1]-sum(common))<1e-7)
  list(total=total,counts=c(base_tiles=sum(count),overlap_tiles=sum(count[support]),
      match=sum(common),dyads=sum(x[support,2]),effective=sum(count*w)^2/sum(count*w^2)))
}
# Freeze chromosome membership across the deletions. Within each one
# recalculate common mass in every bin before estimating either arm.
paired_endpoint <- function(sums,other,width) {
  estimates <- list()
  for (i in seq_along(sums)) {
    loss <- combine_bands(sums[[i]],"loss",width)
    reference <- combine_bands(sums[[i]],other,width)
    shared <- pmin(loss[,1],reference[,1])
    a <- balance_band(loss,shared)
    b <- balance_band(reference,shared)
    estimates[[i]] <- rbind(a$total,b$total)
    if (i==1L) support <- rbind(a$counts,b$counts)
  }
  list(counts=support,loss=do.call(rbind,lapply(estimates,function(x) x[1,])),
       reference=do.call(rbind,lapply(estimates,function(x) x[2,])))
}
fit_rows <- function(x,kind) {
  result <- t(apply(x,1,endpoint_fit,kind=kind))
  stopifnot(nrow(result)==20L,ncol(result)==19L)
  result
}
