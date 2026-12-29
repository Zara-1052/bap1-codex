# 29_shipman/deposited_signal.R
# Decode each full 10 kb bin from a BigWig, preserving encoded zeroes.
# Any uncovered base makes the bin unavailable. Coordinates are BED.
# As in the original deposit reader, round once at the tile boundary.
complete_mean <- function(intervals,left,right,width=10000L) {
  edges <- seq.int(left,right,by=width)
  stopifnot(tail(edges,1L)==right)
  if (!nrow(intervals)) return(rep(NA_real_,length(edges)-1L))
  begins <- pmax(left,intervals$start)
  ends <- pmin(right,intervals$end)
  value <- intervals$value
  if (any(!is.finite(value) | value<0 | ends<=begins) || any(head(ends,-1L)>tail(begins,-1L)))
    stop("Invalid or overlapping BigWig runs at ",left,"–",right)
  previous <- findInterval(edges,ends)
  first <- pmin(previous+1L,length(value))
  span <- ends-begins
  part <- pmax(0L,pmin(edges-begins[first],span[first]))
  part[previous==length(value)] <- 0L
  covered <- c(0,cumsum(span))[previous+1L]+part
  # Keep the archived order of sequential double addition before
  # subtracting integrals at the two ends of each bin.
  np <- reticulate::import("numpy",convert=FALSE)
  sums <- array_from_file(np$cumsum(span*value,dtype="float64"))
  mass <- c(0,sums)[previous+1L]+part*value[first]
  mean <- diff(mass)/width
  stopifnot(all(diff(covered)<=width),all(mean> -1e-8))
  mean[diff(covered)<width] <- NA_real_
  float32(pmax(0,mean))
}

# A local file is accepted only for the matching archived source.
# Divide each chromosome into consecutive 5 Mb requests.
read_chromosome <- function(path,chrom,size,width=10000L) {
  length_used <- size%/%width*width
  starts <- seq.int(0L,length_used-1L,by=5000000L)
  unlist(lapply(starts,function(left) {
    right <- min(length_used,left+5000000L)
    entries <- read_bigwig(path,chrom,left,right)
    stopifnot(attr(entries,"chrom_length")==size)
    complete_mean(entries,left,right,width)
  }),use.names=FALSE)
}

# The original 99th percentile was computed on a single-precision
# vector. Both the fractional rank and interpolation were float32.
# Preserve the precise choice and report the ordinary double result too.
upper_percentile <- function(x) {
  x <- sort(x[is.finite(x)])
  position <- float32((length(x)-1L)*float32(.99))
  i <- floor(position)+1L
  h <- position-floor(position)
  if (h==0) return(x[i])
  gap <- float32(x[i+1L]-x[i])
  if (h<.5) float32(x[i]+float32(gap*h)) else float32(x[i+1L]-float32(gap*(1-h)))
}

# Recreate the archived fixed-seed sample of five valid bins per
# chromosome. This identifies the check locations. Comparing their
# signals with the raw BigWig requires the original file.
probe_locations <- function(values,rng) {
  available <- which(is.finite(values))
  stopifnot(length(available)>.6*length(values))
  as.integer(array_from_file(rng$choice(as.integer(available-1L),size=5L,replace=FALSE)))
}
