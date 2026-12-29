# 29_chromhmm/covered_bins.R
# Convert zero-based BED positions to a one-based index on the
# concatenated mm10 200 bp grid. Explicit chromosome offsets keep
# the last partial bin before the start of the next chromosome.
bin_bounds <- function(regions,sizes) {
  k <- match(regions$chrom,sizes$chrom)
  offset <- cumsum(sizes$bins)-sizes$bins
  start <- regions$start
  end <- regions$end
  if (anyNA(k) || any(start<0 | end<=start | end>sizes$bp[k])) {
    print(head(regions[is.na(k) | start<0 | end<=start | end>sizes$bp[k]]))
    stop("Interval outside the selected chromosomes")
  }
  data.table(first=as.integer(offset[k]+start%/%200L+1L),
             last=as.integer(offset[k]+(end-1L)%/%200L+1L))
}
covered_bins <- function(bounds) {
  lengths <- bounds$last-bounds$first+1L
  sort.int(unique(rep(bounds$first-1L,lengths)+sequence(lengths)),method="radix")
}
# Return how many of the sorted selected bins touch each interval.
hit_count <- function(bounds,selected) {
  findInterval(bounds$last,selected)-findInterval(bounds$first-1L,selected)
}

# Keep exact interval membership alongside the amount of territory
# occupied once or more. Each peak is counted at most once in each
# state, even if it intersects several disjoint segments.
overlap_summary <- function(peaks,state_bins,sizes) {
  bounds <- bin_bounds(peaks,sizes)
  marked <- covered_bins(bounds)
  denominator <- sum(sizes$bins)
  p_genome <- length(marked)/denominator
  hits <- lapply(state_bins,function(index) hit_count(bounds,index))
  effects <- rbindlist(lapply(names(state_bins),function(name) {
    index <- state_bins[[name]]
    shared <- sum(index %in% marked)
    p_state <- shared/length(index)
    peaks_hit <- sum(hits[[name]]>0L)
    data.table(state=name,n_peaks=nrow(peaks),peak_bins=length(marked),state_bins=length(index),
        both_bins=shared,p_state=p_state,p_genome=p_genome,
        fold=if (p_genome>0) p_state/p_genome else NA_real_,
        share_of_peakbins=if (length(marked)) shared/length(marked) else NA_real_,
        peaks_hit=peaks_hit,frac_peaks_hit=peaks_hit/nrow(peaks))
  }))
  list(summary=effects,marked=marked,hits=as.data.table(hits))
}
