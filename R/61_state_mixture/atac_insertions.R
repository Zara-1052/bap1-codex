# 61_state_mixture/atac_insertions.R
# Fragment columns are paired-read left coordinate (zero-based), outer
# span and minimum mate MAPQ. Count points in [start,end), including repeats.
count_points <- function(position,regions) {
  x <- sort.int(as.integer(position),method="radix")
  findInterval(regions$end-1L,x)-findInterval(regions$start-1L,x)
}
count_shifted <- function(left,span,regions) {
  count_points(left+4L,regions)+count_points(left+span-5L,regions)
}

# For selected windows check the six rules directly. Include molecules
# whose left endpoint precedes the interval but whose right endpoint enters it.
check_window <- function(pairs,a,b,max_span) {
  before <- findInterval(a-max_span-1L,pairs$left)
  after <- findInterval(b-1L,pairs$left)
  i <- before+seq_len(after-before)
  high <- pairs[i[pairs$mapq[i]>=30L],c("left","span")]
  u <- unique(high)
  inside <- function(p) as.integer(a<=p & p<b)
  shifted <- function(d) inside(d$left+4L)+inside(d$left+d$span-5L)
  c(end=sum(shifted(u)),end_dup=sum(shifted(high)),mid=sum(inside(u$left+(u$span-1L)%/%2L)),
    end_short=sum(shifted(u)[u$span<100L]),end_long=sum(shifted(u)[u$span>=100L]),
    end_raw=sum(inside(u$left)+inside(u$left+u$span-1L)))
}

# A second pass finds one eligible element per shifted point. Hashing both
# endpoints together ignores sort order and preserves fragments at shared starts.
recount_elements <- function(pairs,centers) {
  good <- pairs$mapq>=30L
  a <- pairs$left[good]
  w <- pairs$span[good]
  radix <- as.numeric(max(w))+1
  stopifnot((max(a)+1)*radix < 2^53,all(diff(centers)>500L))
  first <- !duplicated(a*radix+w)
  tally <- function(point) {
    # First center at or above point - 250, then check its upper distance.
    j <- findInterval(point-251L,centers)+1L
    ok <- j<=length(centers) & abs(centers[j]-point)<=250L
    tabulate(j[ok],length(centers))
  }
  list(n=sum(first),counts=tally(a[first]+4L)+tally(a[first]+w[first]-5L))
}

# Return all six counts for the proposed regions, plus QC and the independent
# histogram for atlas elements. One chromosome of a single library enters here.
count_chromosome_insertions <- function(pairs,regions,chrom_length) {
  delta_left <- diff(pairs$left)
  delta_span <- diff(pairs$span)
  same <- delta_left==0L & delta_span==0L
  stopifnot(all(delta_left>=0L),all(delta_span[delta_left==0L]>=0L),
            all(diff(pairs$mapq)[same]>=0L),min(pairs$left)>=0L,
            max(pairs$left+pairs$span)<=chrom_length)
  # The last record for a pair of endpoints has the largest minimum MAPQ.
  high <- pairs$mapq>=30L
  keep <- high & !c(same,FALSE)
  a <- pairs$left[keep]
  w <- pairs$span[keep]
  stopifnot(min(w)>=10L)
  short <- w<100L
  shifted <- count_shifted(a,w,regions)
  duplicates <- high & !keep
  shifted_dup <- shifted+count_shifted(pairs$left[duplicates],pairs$span[duplicates],regions)
  shifted_short <- count_shifted(a[short],w[short],regions)
  counts <- cbind(end=shifted,end_dup=shifted_dup,mid=count_points(a+(w-1L)%/%2L,regions),
    end_short=shifted_short,end_long=shifted-shifted_short,
    end_raw=count_points(a,regions)+count_points(a+w-1L,regions))
  stopifnot(min(counts)>=0L)
  probes <- unique(unlist(lapply(split(seq_len(nrow(regions)),regions$panel),function(i)
    c(i[length(i)%/%2L+1L],i[which.max(shifted[i])]))))
  largest <- max(pairs$span)
  for (i in probes) {
    check <- check_window(pairs,regions$start[i],regions$end[i],largest)
    if (!all(counts[i,]==check)) {
      print(regions[i,])
      print(rbind(counts[i,],check))
      stop("Insertion check failed")
    }
  }
  elements <- regions$panel=="elements"
  audited <- recount_elements(pairs,regions$start[elements]+250L)
  stopifnot(audited$n==length(a),all(audited$counts==shifted[elements]))
  qc <- data.frame(proper=nrow(pairs),q30=sum(high),unique=length(a),short=sum(short),
    checks=length(probes),minimum_span=min(w),maximum_span=max(w))
  list(counts=counts,qc=qc,recount=audited$counts)
}
