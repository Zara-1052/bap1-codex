# 22_ubiquitin/bin_annotations.R
# Class labels for histone assays and 50 bp control-peak overlays.
class_names <- c("quiet_inter","quiet_genic","flank","ub_other","active","bivalent","me3_only","unreadable")
overlay_names <- c("none","up","down","invariant")
mouse_autosomes <- paste0("chr",1:19)
bin_bp <- 50L

# Use the BED columns exactly as supplied in this analysis. Column headers
# are absent in the consensus and full-width peak files.
read_bed <- function(path) {
  x <- data.table::fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
  x <- x[chrom %in% mouse_autosomes]
  if (!nrow(x) || any(x$start < 0 | x$end <= x$start)) stop("Check intervals in ",path)
  x
}
read_gene_spans <- function(path) {
  source <- data.table::fread(path,colClasses=list(character="Chromosome"))
  spans <- source[, .(chrom=paste0("chr",Chromosome),start=Start,end=End,name=Name)]
  spans[chrom %in% mouse_autosomes]
}

# Mark a bin if it touches at least one base of any [start,end) interval.
# Two endpoints in the same bin can accumulate several increments. Counting
# events with tabulate() preserves that multiplicity before taking the union.
overlap_bins <- function(intervals,n_bins) {
  first <- pmin(intervals$start %/% bin_bp + 1L,n_bins + 1L)
  after <- pmin((intervals$end - 1L) %/% bin_bp + 2L,n_bins + 1L)
  coverage <- cumsum(tabulate(first,nbins=n_bins) - tabulate(after,nbins=n_bins))
  coverage > 0L
}

# A terminal partial bin is padded with inaccessible bases. This recreates
# the old 50-base denominator. Report each bin's fraction separately from
# the additional exclusion of assembly gaps.
bin_readability <- function(path,chr,size) {
  interval <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,size))
  sequence <- Rsamtools::scanFa(path,param=interval)[[1L]]
  bases <- charToRaw(as.character(sequence))
  stopifnot(length(bases)==size)
  n_bins <- ceiling(size/bin_bp)
  accessible <- numeric(n_bins)
  for (first in seq.int(1L,n_bins,by=100000L)) {
    last <- min(first + 99999L,n_bins)
    x <- bases[((first-1L)*bin_bp + 1L):min(last*bin_bp,size)]
    if (length(x) %% bin_bp) x <- c(x,rep(charToRaw("N"),bin_bp - length(x) %% bin_bp))
    accessible[first:last] <- colMeans(matrix(x != charToRaw("N"),nrow=bin_bp))
  }
  accessible
}

# Give each bin exactly one primary label. Control H3K27me3 and activity
# can coincide in the same 50 bp bin even if the two peak intervals are
# adjacent. This operational class does not demonstrate molecular bivalency.
control_classes <- function(peaks,genes,gaps,readability,flank_bp=5000L) {
  active <- peaks$ac | peaks$k4 | peaks$atac
  core <- peaks$me3 | active | peaks$ub
  index <- seq_along(core)
  width <- flank_bp %/% bin_bp
  sums <- c(0L,cumsum(core))
  near <- sums[pmin(index+width,length(core))+1L] - sums[pmax(index-width,1L)] > 0L
  label <- integer(length(core))
  label[genes] <- 1L
  label[near] <- 2L
  label[peaks$ub] <- 3L
  label[active & !peaks$me3] <- 4L
  label[active & peaks$me3] <- 5L
  label[!active & peaks$me3] <- 6L
  label[readability < .5 | gaps] <- 7L
  label
}

# Merge touching H3K27ac regions before finding the nearest edge from
# a bin's midpoint. Use right-closed distances outside peaks, and code
# zero for *any* overlap of the bin with a control H3K27ac peak.
ac_distance <- function(peaks,n_bins) {
  limits <- c(500,1000,2000,5000,10000,20000,50000,100000,200000,500000)
  if (!nrow(peaks)) return(rep(length(limits)+1L,n_bins))
  merged <- IRanges::reduce(IRanges::IRanges(peaks$start + 1L, peaks$end))
  left <- IRanges::start(merged) - 1L
  right <- IRanges::end(merged)
  center <- (seq_len(n_bins)-1L)*bin_bp + 25L
  j <- findInterval(center,left)
  lower <- center - right[pmax(j,1L)]
  upper <- left[pmin(j+1L,length(left))] - center
  lower[j==0L] <- Inf
  upper[j==length(left)] <- Inf
  distance <- pmin(pmax(lower,0),upper)
  code <- 1L + findInterval(distance,limits,left.open=TRUE)
  code[overlap_bins(peaks,n_bins)] <- 0L
  code
}

# Combine adjacent readable bins only while class, DiffBind overlay and
# control H3K27ac membership are all constant. A separate element ID joins
# adjacent active bins even when their overlays differ.
readable_segments <- function(chr,label,overlay,peaks,segment_offset,element_offset) {
  active <- label == 4L
  stopifnot(all(active == ((peaks$ac | peaks$k4 | peaks$atac) & !peaks$me3 & label <= 6L)))
  key <- label * 8L + overlay * 2L + peaks$ac
  key[label > 6L] <- -1L
  starts <- c(1L,which(diff(key) != 0L) + 1L)
  ends <- c(tail(starts,-1L) - 1L,length(key))
  keep <- key[starts] >= 0L
  all_ids <- rep(-1L,length(starts))
  all_ids[keep] <- segment_offset + seq_len(sum(keep)) - 1L
  bin_segment <- rep(all_ids,times=ends-starts+1L)
  stopifnot(all((bin_segment >= 0L) == (label <= 6L)))
  first <- starts[keep]
  last <- ends[keep]
  elements <- active & !shift(active,fill=FALSE)
  element_id <- cumsum(elements) + element_offset - 1L
  element_id[!active] <- -1L
  segments <- data.table(seg=all_ids[keep],chrom=chr,b0=first-1L,b1=last,n_bins=last-first+1L,
                         lab=label[first],ovl=overlay[first],acbit=as.integer(peaks$ac[first]))
  for (mark in names(peaks)) {
    integral <- c(0L,cumsum(peaks[[mark]]))
    fraction <- (integral[last+1L] - integral[first]) / segments$n_bins
    segments[, (paste0("frac_",mark)) := fraction]
  }
  segments[, element := element_id[first]]
  stopifnot(sum(segments$n_bins) == sum(label <= 6L))
  list(bin_segment=bin_segment,segments=segments,n_elements=sum(elements))
}
