# 24_normalization/spike_free.R
# Independent implementation of the count parser and automatic
# turning points used by ChIPseqSpikeInFree 1.2.6 in this study.
# A bin has counts per million per kb on the horizontal axis. Each
# ordinate is the fraction of reads accumulated up to that cutoff.

# The source sets the entire row to zero if any sample exceeds 150.
# The library denominator was evaluated before removing that row.
cumulative_read_fraction <- function(counts,bin_size,step=.05) {
  depth <- colSums(counts)
  included <- depth>1e6
  if (!all(included)) print(data.frame(sample=names(depth),depth,included))
  x <- counts[,included,drop=FALSE]
  cpm <- sweep(x,2L,depth[included],"/")*1e6*(1000/bin_size)
  extreme <- rowSums(cpm>150)>0
  cpm[extreme,] <- 0
  largest <- ceiling(max(cpm))
  threshold <- seq(0,largest,by=step)
  if (step>largest || length(threshold)<100L) threshold <- seq(0,largest,by=largest/100)
  ordinates <- vapply(seq_len(ncol(cpm)),function(i) {
    values <- cpm[,i]
    positive <- values[values>0]
    levels <- sort(unique(positive),method="radix")
    index <- findInterval(threshold,levels)
    at <- which(c(TRUE,diff(index)>0))
    total <- sum(positive)
    # Preserve chromosome and bin order when summing. Even very small
    # changes can move the first turn of a nearly flat density. Only
    # repeat a sum at thresholds admitting a new height.
    mass <- numeric(length(threshold))
    for (j in seq_along(at)) {
      start <- at[j]
      fraction <- sum(positive[positive<=threshold[start]])/total
      if (fraction>.999) {
        mass[start] <- fraction
        if (start<length(mass)) mass[(start+1L):length(mass)] <- 1
        break
      }
      end <- if (j<length(at)) at[j+1L]-1L else length(mass)
      mass[start:end] <- fraction
    }
    mass
  },numeric(length(threshold)))
  colnames(ordinates) <- colnames(x)
  keep <- rowSums(ordinates)!=ncol(ordinates)
  data.frame(cutoff=threshold[keep],ordinates[keep,,drop=FALSE],check.names=FALSE)
}

# The first turn is read from the density of the lower portion of a
# second density grid. The last turn is the final local extremum of
# the first density unless the estimated upper tail is very short.
automatic_turns <- function(cutoff,fraction) {
  use <- fraction>0 & fraction<.99
  y <- fraction[use]
  x <- as.numeric(as.character(cutoff[use]))
  smooth <- density(y)
  peak <- smooth$x[which.max(smooth$y)]
  lower <- density(smooth$x[smooth$x<peak])
  first_y <- lower$x[which.max(lower$y)]
  first_x <- x[which(y>=first_y)[1L]]
  slope_changes <- diff(smooth$y)
  extrema <- which(head(slope_changes,-1L)*tail(slope_changes,-1L)<0)+1L
  last_y <- smooth$x[if (length(extrema)) max(extrema) else which.max(smooth$y)]
  last_x <- x[which(y>=last_y)[1L]]
  fallback <- max(y)-round(last_y,4L)<.01
  corrected_y <- last_y
  corrected_x <- last_x
  if (fallback) {
    # In this rarely used branch the package searched only the tail of
    # the increments but indexed the original vector with that relative
    # position. Keep both the exact source result and the shifted index.
    positive <- which(diff(y)>0)
    increments <- diff(y)[positive]
    k <- which.max(increments)
    threshold <- max(.001,min(increments))
    relative <- which(increments[k:length(increments)]<=threshold)[1L]
    j <- positive[relative]+1L
    correct <- positive[k+relative-1L]+1L
    last_y <- y[j]
    last_x <- x[j]
    corrected_y <- y[correct]
    corrected_x <- x[correct]
  }
  data.table::data.table(first_x=first_x,first_y=round(first_y,4L),last_x=last_x,
                last_y=round(last_y,4L),fallback=fallback,
                corrected_x=corrected_x,corrected_y=round(corrected_y,4L))
}

# The reported package scale is rounded after the QC gate. The study
# used unrounded log2(slope/max slope) in its normalization comparison.
spike_free_factors <- function(profile) {
  records <- data.table::rbindlist(lapply(names(profile)[-1L],function(label) {
    turns <- automatic_turns(profile$cutoff,profile[[label]])
    turns[,name:=label]
    turns
  }))
  records[,SLOPE:=(last_y-first_y)/(last_x-first_x)]
  records[,corrected_slope:=(corrected_y-first_y)/(corrected_x-first_x)]
  records[,QC:=ifelse(last_x>=1.2,"pass","fail: complete loss, input or poor enrichment")]
  records[,TURNS:=paste(first_x,first_y,last_x,last_y,sep=",")]
  records[,SF:=NA_real_]
  records[QC=="pass",SF:=round(max(SLOPE)/SLOPE,2L)]
  records[SF==0,SF:=1]
  records[,a:=log2(SLOPE/max(SLOPE))]
  records
}

