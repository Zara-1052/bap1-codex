# 29_visibility/depth_draws.R
# A sampling unit is one eligible fragment. Reuse its draw in
# every overlapping interval, including both sides of a summit.
source("29_visibility/fragment_visibility.R")

# Offset the half-open chromosome coordinates without integer
# overflow. Positions remain whole numbers in double precision.
fragment_key <- function(ch,start) {
  stopifnot(all(ch %in% 1:19),all(start>=0 & start<1e9))
  1e9*ch+start
}
midpoint_hits <- function(spots,ref,segments) {
  z <- mapped_interval(spots,ref)[outcome==5L]
  ids <- sort(fragment_key(z$ch,z$mid),method="radix")
  chromosome <- as.integer(sub("^chr","",segments$chrom))
  start <- fragment_key(chromosome,segments$start)
  end <- fragment_key(chromosome,segments$end)
  before <- findInterval(start,ids,left.open=TRUE)
  after <- findInterval(end,ids,left.open=TRUE)
  list(ids=ids,start=start,end=end,before=before,after=after)
}
digest_int <- function(x) {
  bytes <- writeBin(as.integer(x),raw(),size=4L,endian="little")
  digest::digest(bytes,algo="sha256",serialize=FALSE)
}

# PCG64 chooses zero-based offsets among the sorted midpoints.
# Convert to R indices only when indexing. Equal-position reads
# are still distinct members of this without-replacement draw.
thin_spots <- function(hits,target,seed,trials,group=NULL) {
  np <- reticulate::import("numpy",convert=FALSE)
  aggregate <- function(x) if (is.null(group)) x else rowsum(x,group)[,1L]
  observed <- aggregate(hits$after-hits$before)
  n <- length(hits$ids)
  stopifnot(n>=target,target>0L)
  values <- matrix(0L,length(observed),trials)
  checks <- list()
  for (trial in seq_len(trials)-1L) {
    rng <- np$random$default_rng(as.list(as.integer(c(seed,trial))))
    chosen <- as.integer(reticulate::py_to_r(rng$choice(as.integer(n),size=as.integer(target),
                                   replace=FALSE,shuffle=FALSE)))
    keep <- integer(n)
    keep[chosen+1L] <- 1L
    hits_before <- c(0L,cumsum(keep))
    count <- aggregate(hits_before[hits$after+1L]-hits_before[hits$before+1L])
    stopifnot(tail(hits_before,1L)==target,all(count>=0L & count<=observed))
    if (n==target) stopifnot(all(count==observed))
    if (trial==0L) {
      selected <- sort(hits$ids[chosen+1L],method="radix")
      direct <- findInterval(hits$end,selected,left.open=TRUE)-findInterval(hits$start,selected,left.open=TRUE)
      stopifnot(all(aggregate(direct)==count))
    }
    checks[[trial+1L]] <- data.table(trial,used=target,counts=sum(count),zero=sum(count==0L),
        direct_check=trial==0L,selected_sha=digest_int(chosen),counts_sha=digest_int(count))
    values[,trial+1L] <- count
  }
  list(observed=observed,draws=values,checks=rbindlist(checks))
}
