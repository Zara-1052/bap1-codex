# 29_parmar_method/length_scaling.R
# An imported BigWig run starts at a one-based inclusive coordinate.
# Restore the original 50 bp heights, filling omitted bases with zero.
signal_grid <- function(path,chr,size) {
  span <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,size))
  runs <- rtracklayer::import.bw(path,which=span)
  first <- IRanges::start(runs)-1L
  end <- IRanges::end(runs)
  stopifnot(all(first%%50L==0L),all(end%%50L==0L | end==size))
  bins <- (end-1L)%/%50L+1L-first%/%50L
  signal <- numeric(ceiling(size/50))
  signal[rep(first%/%50L,bins)+sequence(bins)] <- rep(runs$score,bins)
  signal
}

# The integral at BED coordinate p includes all bases before p. A
# boundary through a 50 bp bin contributes only the covered bases.
# Prefixing a zero handles a region starting exactly at the origin.
integrate_grid <- function(x) {
  prefix <- c(0,cumsum(x*50))
  padded <- c(x,0)
  function(p) {
    inside <- p%/%50L+1L
    prefix[inside]+(p%%50L)*padded[inside]
  }
}

# Reproduce the scale-regions partition on [start,end), with a
# minimum width of one base even in a region shorter than n_bins.
# Floor each multiple of the binary width, matching linspace.
# Integrate locally to avoid subtracting large chromosome totals.
scaled_bins <- function(x,start,end,n_bins=2000L) {
  width <- end-start
  if (width<10L) return(numeric(n_bins))
  first <- start%/%50L
  area <- integrate_grid(x[(first+1L):((end-1L)%/%50L+1L)])
  left <- start%%50L+as.integer((0:(n_bins-1L))*(width/n_bins))
  right <- pmax.int(c(left[-1L],start%%50L+width),left+1L)
  (area(right)-area(left))/(right-left)
}

# The two deepTools output files use different precision. Preserve
# full values for the principal R estimate. Keep both edges so the
# text tally can also be checked with strand-dependent bin order.
scaled_signal <- function(x,start,end) {
  bins <- scaled_bins(x,start,end)
  values <- unique(bins)
  tab <- as.numeric(sprintf("%.4g",values))[match(bins,values)]
  gz <- as.numeric(sprintf("%.6f",values))[match(bins,values)]
  c(precise=sum(bins),mat=sum(gz),tab=sum(tab),left=tab[1],right=tab[length(tab)],
    mat_first=gz[1],mat_last=gz[length(gz)])
}

# For a single chromosome and a single track, retain the frequency
# distribution used for the per-track percentile sensitivity. These
# positive bins differ from the cross-track union used in 24e3.
unmasked_heights <- function(x,exclude) {
  use <- x>0 & !overlap_bins(exclude,length(x))
  heights <- x[use]
  values <- unique(heights)
  data.table(height=values,n=tabulate(match(heights,values),nbins=length(values)))
}
percentile_99 <- function(counts) {
  x <- counts[,.(n=sum(n)),by=height][order(height)]
  rank <- 1+.99*(sum(x$n)-1)
  pair <- x$height[findInterval(c(floor(rank),ceiling(rank))-1,cumsum(x$n))+1L]
  pair[1]+(rank-floor(rank))*(pair[2]-pair[1])
}
