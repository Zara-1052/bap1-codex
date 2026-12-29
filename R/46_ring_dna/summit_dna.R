# 46_ring_dna/summit_dna.R
# Recompute from raw integers rather than reusing the typed signal tracks.
# Fields are in percentages. The three columns within a pool are 5mCG,
# 5hmCG and total modified CG, including modified calls of unresolved type.
source("shared/dyad_counts.R")
summit_zones <- c("core","near","flank","outer")
gu_ids <- paste0("GSM",5683981:5683988)
lab_fields <- function(pools) as.vector(outer(c("mc","hmc","total"),pools$sample_id,
                                   function(k,id) paste(id,k,sep="_")))
observed_dyads <- function(chr,pools,total_only=FALSE) {
  raw <- common_dyads(chr,pools)
  lab <- lapply(raw$counts,function(count) (count/raw$depth)*100)
  if (total_only) {
    percentages <- lab$total
  } else {
    percentages <- do.call(cbind,unname(lab))[,as.vector(t(matrix(1:48,nrow=16)))]
    colnames(percentages) <- lab_fields(pools)
  }
  gu <- readRDS(file.path("46_ring_dna/gu",paste0(chr,".rds")))
  idx <- match(raw$pos,gu$pos)
  stopifnot(!anyNA(idx),all(raw$pos==gu$pos[idx]),identical(colnames(gu$milli),gu_ids))
  list(pos=raw$pos,lab=percentages,gu=gu$milli[idx, ]/10,
       n_removed=length(gu$pos)-length(idx),max_depth=max(raw$depth))
}

# Take a mean across sites in each zone, even if two peaks share sites.
# For flanks remove the inner window's sum before dividing by the number
# of CGs. Preserve binary64 accumulation in source order for the large
# prefix sums. Base R cumsum can use extended precision on this machine.
summit_means <- function(pos,percent,center) {
  np <- reticulate::import("numpy",convert=FALSE)
  limits <- list(core=c(0L,200L),near=c(0L,500L),flank=c(501L,2000L),outer=c(2001L,5000L))
  bounds <- lapply(limits,function(z) {
    outside <- site_bounds(pos,center-z[2],center+z[2]+1L)
    inside <- site_bounds(pos,center-z[1]+1L,center+z[1])
    if (z[1]==0) inside <- list(left=integer(length(center)),right=integer(length(center)),n=integer(length(center)))
    list(all=outside,inner=inside,n=outside$n-inside$n)
  })
  counts <- vapply(bounds,"[[",integer(length(center)),"n")
  result <- array(NA_real_,dim=c(length(center),length(bounds),ncol(percent)),
                  dimnames=list(NULL,names(bounds),colnames(percent)))
  for (j in seq_len(ncol(percent))) {
    prefix <- c(0,array_from_file(np$cumsum(np$array(percent[,j]),dtype="float64")))
    interval_sum <- function(b) prefix[b$right+1L]-prefix[b$left+1L]
    for (zone in names(bounds)) {
      b <- bounds[[zone]]
      total <- interval_sum(b$all)-interval_sum(b$inner)
      result[,zone,j] <- total/ifelse(b$n>0,b$n,NA_real_)
    }
  }
  # Direct predicates at one supported summit for every zone guard
  # against assigning a boundary site to both the center and arms.
  for (zone in names(bounds)) {
    j <- tail(which(counts[,zone]>0),1)
    width <- limits[[zone]]
    distance <- abs(pos-center[j])
    selected <- which(distance>=width[1] & distance<=width[2])
    stopifnot(length(selected)==counts[j,zone],
              max(abs(colMeans(percent[selected,,drop=FALSE])-result[j,zone,]))<1e-5)
  }
  stopifnot(min(counts)>=0,min(result,na.rm=TRUE)> -1e-5,max(result,na.rm=TRUE)<100+1e-5)
  list(n=counts,percent=float32(result))
}
