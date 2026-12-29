# 29_sides/non_cg_windows.R
# Align the 29w01 intervals with strand-oriented observations
# from the original combined tracks and 66d2 pilot reconstructions.
source("29_polycomb/anchor_regions.R")
source("29_polycomb/flank_tiles.R")
source("66_noncg/pilot_sites.R")
ch_root <- "29_sides/tables/noncg"
chromosomes <- fread("04_reference/tables/sequence.tsv")
bp <- setNames(chromosomes$length,chromosomes$chrom)
ch_fields <- c("landmark","chrom","start","end","region","side","id")
ch_panels <- c("CAC","CAother","CC","CTC","CTother","excluded")
ch_windows <- function() {
  x <- fread("29_polycomb/tables/window_rna/window_rna_counts.tsv.gz",select=ch_fields)
  stopifnot(!anyDuplicated(x$id),all(x$start>=0L),all(x$end>x$start))
  x
}
# Include adjacent intervals in the same read. The original
# boundaries remain available for restoring overlapping windows.
occupied_windows <- function(x) {
  union <- IRanges::reduce(IRanges::IRanges(x$start+1L,x$end))
  data.table(start=IRanges::start(union)-1L,end=IRanges::end(union))
}
# Keep the CpG or ambiguous category in the quality report only.
# The other five labels remain disjoint. A G on the reference is
# coded in the direction of its reverse-complement cytosine.
classify_context <- function(code) {
  labels <- context_labels[code+1L]
  value <- rep(6L,length(code))
  value[startsWith(labels,"CA")] <- 2L
  value[labels=="CAC"] <- 1L
  value[startsWith(labels,"CC")] <- 3L
  value[startsWith(labels,"CT")] <- 5L
  value[labels=="CTC"] <- 4L
  value
}

# Group observed positions into disjoint segments separated by
# window endpoints. A prefix difference reassigns the shared segment
# to every requested overlapping interval exactly once.
context_sums <- function(x,position,code,values,source) {
  stopifnot(length(position)>0L,all(diff(position)>0L),length(code)==length(position),
            nrow(values)==length(position),min(values)>=0,max(values)<=1)
  cuts <- sort(unique(c(x$start,x$end)))
  first <- match(x$start,cuts)
  after <- match(x$end,cuts)
  n <- length(cuts)-1L
  bin <- findInterval(position,cuts)
  type <- classify_context(code)
  stopifnot(all(bin>=1L & bin<=n))
  cell <- bin+n*(type-1L)
  count <- matrix(tabulate(cell,nbins=n*6L),nrow=n)
  edges <- tile_prefix(count)
  size <- edges[after,]-edges[first,]
  columns <- list()
  # A literal interval count on seven windows per chromosome checks
  # the shared-segment reconstruction for all six categories.
  probe <- floor(seq(1,nrow(x),length.out=7))
  bounds <- site_bounds(position,x$start[probe],x$end[probe])
  for (id in colnames(values)) {
    v <- values[,id]
    sums <- rowsum(v,cell,reorder=FALSE)
    groups <- numeric(n*6L)
    groups[as.integer(rownames(sums))] <- sums[,1L]
    cumulative <- tile_prefix(matrix(groups,nrow=n))
    signal <- cumulative[after,]-cumulative[first,]
    stopifnot(min(signal)>=-1e-6,all(signal<=size+1e-5))
    for (i in seq_along(probe)) {
      index <- bounds$left[i]+seq_len(bounds$n[i])
      observed <- tabulate(type[index],nbins=6L)
      direct <- vapply(1:6,function(j)sum(v[index[type[index]==j]]),0)
      stopifnot(all(size[probe[i],]==observed),all(abs(signal[probe[i],]-direct)<=1e-5))
    }
    for (j in 1:5) {
      key <- paste(source,id,ch_panels[j],sep="_")
      columns[[paste0(key,"_n")]] <- as.integer(size[,j])
      columns[[paste0(key,"_m")]] <- signal[,j]
    }
  }
  qc <- data.table(chrom=x$chrom[1L],kind=source,sids=paste(colnames(values),collapse=","),n=nrow(x),
          unrepeated_positions=length(position),bad=sum(code==16L),n_CAC=sum(code==1L),n_CA=sum(code<4L))
  list(qc=qc,observations=as.data.table(columns))
}

