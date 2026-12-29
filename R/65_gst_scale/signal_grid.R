# 65_gst_scale/signal_grid.R
# The laboratory tracks store single precision values from aligned
# 50 bp bins. Keep one dictionary per track and chromosome. Even
# when values are rounded for display, the dictionary is not rounded.
source("65_gst_runs/input_tables.R")
chromosomes <- c(autosomes,"chrX")
grid_dir <- Sys.getenv("GST_GRID","65_gst_scale/grid")
width_bp <- 50L
reference <- read.delim("04_reference/tables/sequence.tsv")
bp <- setNames(reference$length[match(chromosomes,reference$chrom)],chromosomes)
# The historical audit reserved an extra empty bin if a chromosome
# length divided exactly by 50. Other analyses use ceiling(bp/50).
bins <- bp%/%width_bp+1L
valid_bins <- (bp-1L)%/%width_bp+1L

pack_grid <- function(x) {
  book <- sort(unique(x),method="radix")
  stopifnot(length(book)>0L,all(is.finite(book)),all(book>=0))
  code <- match(x,book)-1L
  size <- if (length(book)<=256L) 1L else if(length(book)<=65536L) 2L else 4L
  bytes <- writeBin(code,raw(),size=size,endian="little")
  list(book=book,size=size,n=length(x),bytes=bytes)
}
unpack_codes <- function(grid) {
  readBin(grid$bytes,integer(),n=grid$n,size=grid$size,signed=grid$size==4L,endian="little")+1L
}
read_grid <- function(track,chr,kind=NULL) {
  label <- if(is.null(kind)) track else paste(track,kind,sep="__")
  readRDS(file.path(grid_dir,label,paste0(chr,".rds")))
}
track_values <- function(track,chr,kind=NULL,clip=FALSE) {
  grid <- read_grid(track,chr,kind)
  x <- grid$book[unpack_codes(grid)]
  if (clip) return(x[seq_len(valid_bins[chr])])
  x
}
read_scale <- function(file) read_gst(file,scale_tables)
