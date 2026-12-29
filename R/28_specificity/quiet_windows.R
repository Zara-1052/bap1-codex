# 28_specificity/quiet_windows.R
# Quiet windows are sampled on a compressed axis of readable bins. A
# missing sequence stretch may lie inside a window. A peak, flank,
# chromosome boundary or excluded artifact cannot be crossed.

# Consecutive quiet bins with no intervening break share a run. Keep the
# address in the concatenated 50 bp coordinate system, and the number
# of eligible bins remaining in the run including the current bin.
quiet_space <- function(pool_dir,index,displaced,release,space) {
  positions <- available <- lengths <- fragments <- statistics <- list()
  for (chr in index$chrom) {
    bins <- readRDS(file.path(pool_dir,paste0(chr,".rds")))
    if (release=="local") bins <- historical_mask(bins,chr,displaced)
    mask <- bins$cre
    if (release %in% c("local","corrected")) mask <- mask | bins$blacklist
    if (release %in% c("float32","width_only")) mask <- rep(FALSE,length(mask))
    quiet <- quiet_bins(bins,space,release)
    traversable <- quiet | (as.integer(bins$lab)==7L & !mask)
    selected <- which(quiet)
    run <- cumsum(!traversable)[selected]
    sizes <- rle(run)$lengths
    positions[[chr]] <- bins$offset+selected-1L
    available[[chr]] <- rep(cumsum(sizes),times=sizes)-seq_along(selected)+1L
    lengths[[chr]] <- bins$rf[selected]*50
    fragments[[chr]] <- sum(bins$counts[selected,,drop=FALSE])
    statistics[[chr]] <- data.table(chrom=chr,bins=length(selected),runs=length(sizes),
       uninterrupted=1L+sum(diff(selected)>1L),max_quiet_bins=max(sizes),
       fragments=fragments[[chr]],nonN_bp=sum(lengths[[chr]]))
  }
  # The historical scalar reduced the bin-width products in float32.
  # This differs from the earlier error accumulating successive genomic
  # positions at that precision. Retain both totals for inspection.
  all_bp <- unlist(lengths,use.names=FALSE)
  printed <- as.numeric(reticulate::py_to_r(np$sum(np$asarray(all_bp,dtype="float32"))))
  list(position=unlist(positions,use.names=FALSE),remaining=unlist(available,use.names=FALSE),
       density=sum(unlist(fragments))/printed,area=printed,exact_area=sum(all_bp),
       stats=rbindlist(statistics))
}

# Place the widest targets first. Every attempt takes a fresh packet
# of 4,096 proposed starts. Reject short runs, then try at most the first
# 64 remaining starts in order. Batching packets does not reorder draws.
allocate_windows <- function(space,width,seed,packets=256L) {
  n <- length(space$position)
  rng <- np$random$default_rng(as.integer(seed))
  occupied <- raw(n)
  selected <- rep(NA_integer_,length(width))
  attempts <- probes <- integer(length(width))
  available <- space$remaining
  packet <- packets
  for (i in order(-width,method="radix")) {
    size <- width[i]
    for (trial in 1:200) {
      if (packet==packets) {
        stream <- rng$integers(0L,as.integer(n),size=as.integer(packets*4096L))
        proposals <- as.integer(reticulate::py_to_r(stream$astype("int32")))+1L
        packet <- 0L
      }
      start <- packet*4096L
      packet <- packet+1L
      attempts[i] <- trial
      usable <- 0L
      for (k in seq_len(4096L)) {
        candidate <- proposals[start+k]
        if (available[candidate]<size) next
        usable <- usable+1L
        probes[i] <- probes[i]+1L
        end <- candidate+size-1L
        if (!any(occupied[candidate:end]!=as.raw(0L))) {
          occupied[candidate:end] <- as.raw(1L)
          selected[i] <- candidate
          break
        }
        if (usable>=64L) break
      }
      if (!is.na(selected[i])) break
    }
  }
  success <- !is.na(selected)
  stopifnot(sum(occupied!=as.raw(0L))==sum(width[success]))
  data.table(quiet_start=selected-1L,quiet_bins=width,attempts,probes,placed=success)
}

# Recover half-open genomic spans. Record failures separately so that
# the original target row numbers do not shift after the placement step.
sample_windows <- function(space,index,target_bp,k,ids,draw,seed,kind,universe) {
  width <- as.integer(pmax(1,round(target_bp*k/50)))
  trial <- allocate_windows(space,width,seed)
  trial[,c("peak","draw","seed","kind","universe"):=list(ids-1L,draw,seed,kind,universe)]
  first <- trial$quiet_start+1L
  left <- space$position[first]
  right <- space$position[first+width-1L]+1L
  chr <- findInterval(left,index$offset)
  stopifnot(all(chr==findInterval(right-1L,index$offset),na.rm=TRUE))
  trial[,chrom:=index$chrom[chr]]
  trial[,start:=(left-index$offset[chr])*50L]
  trial[,end:=(right-index$offset[chr])*50L]
  trial
}
