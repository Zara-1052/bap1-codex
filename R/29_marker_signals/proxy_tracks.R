# 29_marker_signals/proxy_tracks.R
# Two original H3K27me1 tracks have generic labels. Reconstruct
# library-specific signal using the outer template span, counting
# every 50 bp bin it touches once.
source("29_sides/flank_panels.R")
marker_root <- "29_marker_signals/tables"
candidates <- c(ctrl="SRR37101540",mut="SRR37101537")
proxy_key <- function() {
  x <- histone_key[stage=="adult" & mark=="k27me1"]
  stopifnot(identical(x$condition,names(candidates)))
  x
}
one_chromosome <- function(path,chr) {
  pq <- reticulate::import("pyarrow.parquet",convert=FALSE)
  index <- as.integer(sub("chr","",chr))
  selection <- list(reticulate::tuple("ch","=",index))
  tab <- pq$read_table(path,columns=as.list(c("ch","left","span","mapq")),filters=selection,use_threads=FALSE)
  y <- as.data.table(reticulate::py_to_r(tab$to_pandas(use_threads=FALSE)))
  stopifnot(nrow(y)>0L,all(y$ch==index),min(y$span)>0L,max(y$left+y$span)<=bp[[chr]])
  y
}
count_touched <- function(y,length_bp) {
  n <- ceiling(length_bp/50)
  left <- y$left
  end <- left+y$span
  # Use end-1, the last covered base, for a half-open template.
  start_bin <- left%/%50L+1L
  after_bin <- (end-1L)%/%50L+2L
  enter <- tabulate(start_bin,nbins=n+1L)
  leave <- tabulate(after_bin,nbins=n+1L)
  coverage <- cumsum(enter-leave)
  stopifnot(min(coverage)>=0L,coverage[n+1L]==0L)
  for (i in floor(n*(1:3)/4))
    stopifnot(coverage[i+1L]==sum(left<50*(i+1L) & end>50*i))
  coverage[seq_len(n)]
}

