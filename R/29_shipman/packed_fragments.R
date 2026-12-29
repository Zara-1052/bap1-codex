# 29_shipman/packed_fragments.R
# The saved fragment is a 12-byte little-endian structure from pairs.cpp.
# It encodes a zero-based autosomal left edge, positive outer span,
# chromosome number, minimum mate MAPQ and read-1 orientation.
decode_templates <- function(bytes) {
  stopifnot(length(bytes)%%12L==0L)
  x <- matrix(bytes,nrow=12L)
  if (any(x[10:12,]!=as.raw(0))) stop("Unexpected record padding")
  left <- readBin(as.raw(x[1:4,]),integer(),n=ncol(x),size=4L,endian="little")
  span <- readBin(as.raw(x[5:6,]),integer(),n=ncol(x),size=2L,signed=FALSE,endian="little")
  data.table(ch=as.integer(x[7L,]),left=left,span=span,mapq=as.integer(x[8L,]),fwd_r1=as.integer(x[9L,]))
}
encode_templates <- function(d) {
  x <- matrix(as.raw(0),nrow=12L,ncol=nrow(d))
  x[1:4,] <- writeBin(as.integer(d$left),raw(),size=4L,endian="little")
  x[5:6,] <- writeBin(as.integer(d$span),raw(),size=2L,endian="little")
  x[7,] <- as.raw(d$ch)
  x[8,] <- as.raw(d$mapq)
  x[9,] <- as.raw(d$fwd_r1)
  as.raw(x)
}
