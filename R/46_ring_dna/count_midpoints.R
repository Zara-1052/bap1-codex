# 46_ring_dna/count_midpoints.R
# Count each retained pair once per genomic midpoint bin and once in
# every summit window that contains the midpoint. Reuse 20d filter rules.
source("20_fragments/fragment_windows.R")
source("shared/formats.R")

# The same fragment can contribute to several overlapping summit queries.
# The 250 bp bins partition the chromosome, including its last partial bin.
count_midpoints <- function(f, centers, chr_length, seed) {
  stopifnot(nrow(f)>0, min(f$left)>=0, min(f$span)>=1, max(f$left+f$span)<=chr_length,
            all(diff(f$span)[diff(f$left)==0L]>=0))
  mid <- f$left + (f$span - 1L) %/% 2L
  include <- midpoint_filters(f)
  widths <- c(200L,500L,2000L)
  n_bins <- ceiling(chr_length / 250)
  bins <- matrix(0L,nrow=n_bins,ncol=length(include),dimnames=list(NULL,names(include)))
  hits <- list()

  # Independently test the source random position for every width, and
  # three 500 bp tile neighborhoods around an observed midpoint.
  np <- reticulate::import("numpy",convert=FALSE)
  rng <- np$random$default_rng(as.integer(seed))
  index <- array_from_file(rng$choice(as.integer(length(centers)),size=3L)) + 1L
  tile_bin <- (mid[length(mid) %/% 2L + 1L] %/% 500L) * 2L
  stopifnot(tile_bin >= 7L,tile_bin+9L<=n_bins)
  for (method in names(include)) {
    retained <- mid[include[[method]]]
    bins[,method] <- tabulate(retained %/% 250L + 1L,nbins=n_bins)
    sorted <- sort.int(retained,method="radix")
    for (j in seq_along(widths)) {
      w <- widths[j]
      observed <- midpoint_count(sorted,centers-w,centers+w)
      point <- centers[index[j]]
      stopifnot(all(observed[centers==point]==sum(abs(retained-point)<=w)))
      hits[[paste0(method,"_",w)]] <- observed
    }
    for (pad in c(0L,1L,7L)) {
      left <- tile_bin-pad
      right <- tile_bin+2L+pad
      count <- sum(bins[(left+1L):right,method])
      stopifnot(count == sum(retained>=250L*left & retained<250L*right))
    }
  }
  stopifnot(all(bins[,"unique"]==bins[,"short"]+bins[,"nucleosomal"]+bins[,"long"]))
  list(summits=as.data.frame(hits),grid=bins,depth=colSums(bins),
       probe=data.frame(width=widths,center=centers[index],tile_start=tile_bin*250L))
}
