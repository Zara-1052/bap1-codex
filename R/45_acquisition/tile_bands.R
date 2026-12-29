# 45_acquisition/tile_bands.R
# For a center on a 50 bp boundary, return the exact mean in 500 bp,
# 1 kb and two 1,500 bp flanks. All start and end points are half open.
source("shared/measurements.R")
bands <- c("tile","near","flank")
panel_positions <- function(tables="45_acquisition/tables") {
  x <- readRDS(file.path(tables,"panel.rds"))[c("chrom","start","end","center")]
  sizes <- GenomeInfoDb::seqlengths(BSgenome.Mmusculus.UCSC.mm10::Mmusculus)
  stopifnot(all(x$center==x$start+250L),all(x$center>=2000L & x$center<=sizes[x$chrom]-2000L),
            all(x$center%%50L==0L),!anyDuplicated(x[c("chrom","start")]))
  x
}
three_bands <- function(heights,center) {
  np <- reticulate::import("numpy",convert=FALSE)
  prefix <- c(0,array_from_file(np$cumsum(np$array(heights),dtype="float64")))
  i <- center%/%50L
  total <- function(radius) prefix[i+radius+1L]-prefix[i-radius+1L]
  middle <- total(10L)
  means <- cbind(tile=total(5L)/10,near=middle/20,flank=(total(40L)-middle)/60)

  # Check an interior site's entire range directly and repeat the
  # source's five near-window checks without using cumulative sums.
  direct <- function(k) {
    left <- i[k]
    c(mean(heights[(left-4L):(left+5L)]),mean(heights[(left-9L):(left+10L)]),
        mean(heights[c((left-39L):(left-10L),(left+11L):(left+40L))]))
  }
  k <- c(1:5,length(center)%/%2L+1L)
  expected <- t(vapply(k,direct,numeric(3)))
  stopifnot(all(abs(expected-means[k, ])<=2e-5+1e-5*abs(expected)),
            all(is.finite(means)),min(means)> -1e-5)
  float32(means)
}
