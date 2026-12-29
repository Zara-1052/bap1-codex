# 29_polycomb/flank_tiles.R
# The two sides of any ring are indexed by their distances in 1 kb
# tiles from the tile containing a landmark. All indices below are
# zero-based. 'after' is the first excluded tile.
ring_boundaries <- data.table(
  low=c(3L,6L,11L,21L,51L,101L,201L,501L,11L),
  high=c(5L,10L,20L,50L,100L,200L,500L,1000L,50L))
ring_boundaries[,ring:=paste0("k",low,"_",high)]
tile_bounds <- function(center,n,low,high) {
  tile <- center%/%1000L
  data.table(left_first=pmax(0L,tile-high),left_after=pmax(0L,tile-low+1L),
             right_first=pmin(n,tile+low),right_after=pmin(n,tile+high+1L))
}
# Retain the same binary64 order on long, nearly constant tracks.
# Masks, weights, boundaries and all arithmetic after the cumulative
# sum are defined in the R code.
tile_prefix <- function(x) {
  np <- reticulate::import("numpy",convert=FALSE)
  rbind(0,array_from_file(np$cumsum(np$array(x),axis=0L,dtype="float64")))
}
both_sides <- function(prefix,bounds) {
  left <- prefix[bounds$left_after+1L,,drop=FALSE]-prefix[bounds$left_first+1L,,drop=FALSE]
  right <- prefix[bounds$right_after+1L,,drop=FALSE]-prefix[bounds$right_first+1L,,drop=FALSE]
  list(left=left[,1L],right=right[,1L],total=left+right)
}
# Check at most five distributed sites per chromosome by summing
# the selected rows directly. An empty side contributes an empty index.
check_flank_rows <- function(input,bounds,total,landmark) {
  index <- floor(seq(1L,nrow(bounds),length.out=min(5L,nrow(bounds))))
  checks <- lapply(index,function(i) {
    b <- bounds[i]
    direct <- c(b$left_first+seq_len(b$left_after-b$left_first),
                b$right_first+seq_len(b$right_after-b$right_first))
    observed <- colSums(input[direct,,drop=FALSE])
    deviation <- abs(observed-total[i,])
    if (any(deviation>1e-6+1e-6*abs(total[i,]))) stop("Flank mismatch at ",landmark[i])
    data.table(landmark=landmark[i],n=length(direct),largest_gap=max(deviation))
  })
  rbindlist(checks)
}
