# 25_ring1b/ring_windows.R
# A measured interval is zero-based and half-open throughout these
# functions. Peak inputs are the full one-based inclusive intervals.

# Use exactly the three windows applied in the earlier read comparison,
# with separate 50 kb flanks farther from the core for a sensitivity.
core_counts <- function(fragments,wide=TRUE) {
  mid <- fragments$left + fragments$span %/% 2L
  in_core <- mid >= 31254032L & mid < 31256791L
  in_flanks <- function(width) {
    (mid >= 31253400L-width & mid < 31253400L) |
      (mid >= 31257400L & mid < 31257400L+width)
  }
  in_narrow <- in_flanks(10000L)
  in_wide <- in_flanks(50000L)
  distinct <- !duplicated(fragments,by=c("left","span"))
  counts <- function(selected) {
    x <- c(core=sum(in_core & selected),flank=sum(in_narrow & selected))
    if (wide) x <- c(x,flankwide=sum(in_wide & selected))
    x
  }
  c(setNames(counts(TRUE),paste0(names(counts(TRUE)),"_all")),
    setNames(counts(distinct),paste0(names(counts(distinct)),"_dedup")))
}

# Number of fragments touching a peak is the number starting before
# its end minus the number already ended at its left boundary. This
# counts a long fragment once in each peak that it touches.
peak_totals <- function(x,peaks) {
  findInterval(peaks$end-1L,sort(x$left,method="radix")) -
    findInterval(peaks$start-1L,sort(x$left+x$span,method="radix"))
}

# Coordinate keys must preserve the integer endpoints. A second field
# retains the old text spelling used in eight-library sensitivity fits.
full_key <- function(chr,start,end) paste(chr,as.integer(start),as.integer(end))
peak_locations <- function(out) {
  calls <- data.table::fread(file.path(out,"lab_call.tsv.gz"))
  x <- calls[,.(seqnames,start,end,source_row=.I)]
  x[,peak:=full_key(seqnames,start,end)]
  stopifnot(!anyDuplicated(x$peak),all(x$start<=x$end))
  x
}
