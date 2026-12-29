# 27_esc/window_features.R
# The 5 kb assay grid is shared across EV responses and peak visibility.
# Left and right are BED boundaries, including a midpoint only on [l,r).

# Count overlapping original intervals, including multiple peaks in
# one window. Starting at its end or ending at its start is disjoint.
interval_counts <- function(x,y) {
  counts <- integer(nrow(x))
  for (chr in unique(x$chrom)) {
    at <- which(x$chrom==chr)
    target <- y[chrom==chr]
    counts[at] <- findInterval(x$end[at],sort(target$start),left.open=TRUE)-
                  findInterval(x$start[at],sort(target$end))
  }
  counts
}

# Number of newly masked bases before each position. A position inside
# an interval includes the part up to, but excluding, that position.
hidden_bases <- function(mask,left,right) {
  cumulative <- c(0,cumsum(mask$end-mask$start))
  next_start <- c(mask$start,Inf)
  before <- function(pos) {
    index <- findInterval(pos,mask$end)+1L
    cumulative[index]+pmax(0,pos-next_start[index])
  }
  before(right)-before(left)
}

# Make wider windows only from complete contiguous groups. A peak need
# touch only one constituent, as does a disqualifying mask.
coarse_grid <- function(raw,width) {
  stopifnot(width %in% c(5L,25L,50L,100L))
  size <- as.integer(width/5L)
  use <- raw[,.(row=.I[seq_len(.N%/%size*size)]),by=chrom]$row
  sub <- raw[use]
  first <- seq.int(1L,nrow(sub),by=size)
  columns <- c("chrom","start","end")
  result <- sub[first,..columns]
  result[,end:=start+width*1000L]
  stopifnot(all(result$end==sub$end[first+size-1L]),all(result$chrom==sub$chrom[first+size-1L]))
  for (signal in c("gc","cg","missing")) {
    total <- colSums(matrix(sub[[signal]],nrow=size))
    result[,(signal):=as.integer(total)]
  }
  for (feature in c("masked","lab_mask","genic","coding","promoter","island","wt_me3","wt_ub","wt_ac")) {
    hits <- colSums(matrix(sub[[feature]],nrow=size))>0
    result[,(feature):=hits]
  }
  result[,active:=wt_ac & !wt_me3]
  result[,quiet:=!genic & !wt_me3]
  result
}

# Optional duplicate and block-specific counts follow the same ordering.
# Exclude tails before aggregating so no observation crosses chromosomes.
coarse_signal <- function(raw,counts,width) {
  k <- as.integer(width/5L)
  parts <- lapply(unique(raw$chrom),function(chr) {
    first <- which(raw$chrom==chr)
    blocks <- length(first)%/%k
    rows <- first[seq_len(blocks*k)]
    result <- rowsum(counts[rows,,drop=FALSE],rep(seq_len(blocks),each=k),reorder=FALSE)
    test <- blocks%/%2L
    ix <- first[(test*k+1L):((test+1L)*k)]
    stopifnot(all(result[test+1L,]==colSums(counts[ix,,drop=FALSE])))
    result
  })
  result <- do.call(rbind,parts)
  rownames(result) <- NULL
  result
}
