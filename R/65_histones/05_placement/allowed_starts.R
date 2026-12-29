# 65_histones/05_placement/allowed_starts.R
# Count legal positions of fixed-width peaks. BED coordinates are
# zero-based, right-exclusive. All counts refer to integer starts.
source("31_panels/spatial.R")

# Both legal and historical pair-count calculations retain one copy
# per target, even for overlapping or duplicated target intervals.
# For an intersection with an allowed segment, remove all positions
# fitting wholly to the left or wholly to the right of this target.
pair_starts <- function(space,target,widths) {
  hit <- findOverlaps(as_ranges(space),as_ranges(target))
  i <- queryHits(hit)
  j <- subjectHits(hit)
  left <- pmax(space$start[i],target$start[j])
  right <- pmin(space$end[i],target$end[j])
  all <- count_starts(space$end[i]-space$start[i],widths)
  before <- count_starts(left-space$start[i],widths)
  after <- count_starts(space$end[i]-right,widths)
  result <- all-before-after
  stopifnot(all(result>=0))
  result
}

# For comparison only, the historical randomizer treated every
# interval [s,E) as an independent chromosome prefix [0,E).
# At width one the total target mass in a prefix is the overlap
# length with that prefix. Extending the query by w-1 bases adds
# min(w-1, E-target_end) where the prefix reaches beyond the target.
prefix_pair_probability <- function(space,target,widths) {
  stopifnot(all(space$end>=max(widths)),all(target$start>=max(widths)-1L))
  denominator <- count_starts(space$end,widths)
  numerator <- numeric(length(widths))
  for (chr in unique(space$chrom)) {
    ends <- sort(as.numeric(space$end[space$chrom==chr]))
    t <- target[target$chrom==chr,]
    if (nrow(t)==0L) next
    tail <- c(rev(cumsum(rev(ends))),0)
    beyond <- function(cut) {
      i <- findInterval(cut,ends)
      tail[i+1L]-(length(ends)-i)*as.numeric(cut)
    }
    base <- sum(beyond(t$start)-beyond(t$end))
    after <- findInterval(t$end,ends)
    eligible <- sum(length(ends)-after)
    # Enumerate only gaps short enough to limit an extension.
    n <- findInterval(t$end+max(widths)-1L,ends)-after
    index <- rep.int(after,n)+sequence(n)
    gaps <- ends[index]-rep.int(t$end,n)
    stopifnot(all(gaps>0))
    histogram <- tabulate(gaps,nbins=max(widths))
    active <- eligible-c(0,cumsum(histogram))
    extra <- c(0,cumsum(active))[widths]
    numerator <- numerator+base+extra
  }
  numerator/denominator
}

# Explicit enumeration for small genomes, with duplicate target rows.
# The correct placement space is disjoint and merged. The historical
# calculation intentionally counts repeated prefixes multiple times.
enumerate_placements <- function(space,target,width) {
  starts <- numeric()
  pairs <- numeric()
  for (i in seq_len(nrow(space))) {
    if (space$end[i]-space$start[i]<width) next
    positions <- seq.int(space$start[i],space$end[i]-width)
    t <- target[target$chrom==space$chrom[i],]
    values <- vapply(positions,function(p) sum(t$start<p+width & t$end>p),integer(1))
    starts <- c(starts,positions)
    pairs <- c(pairs,values)
  }
  c(starts=length(starts),pairs=sum(pairs),hit=sum(pairs>0L))
}
