# 24_scale/section_24e4_native_runs.R
# Can differences in how a BigWig is read explain the scale change?
# Unit: an original BigWig run, then an autosome or a quiet window.
# Inputs: 02a track labels and original files, 22a bin masks, 24d quiet tiles.
# Outputs: tables/trace/native_*.rds with region sums, integrals,
# grid diagnostics and two alternative percentile definitions.
# Working directory: research/R
# Rscript 24_scale/section_24e4_native_runs.R

library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("22_ubiquitin/bin_annotations.R")
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
out <- "24_scale/tables/trace"
labels <- "22_ubiquitin/tables/labels"
sizes <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
tracks <- fread("02_chromatin_signals/tables/chromatin_tracks.tsv")[
  stage=="adult" & role=="primary" & mark %in% c("ub","ac","me3","atac")]
mask <- fread("/media/rs_256/normalization/master_files/manual.mask.ultimate.bed",
               header=FALSE,select=1:3,col.names=c("chrom","start","end"))
tiles <- readRDS(file.path(out,"regions.rds"))$quietwin
marks <- unique(tracks$mark)
focus <- Sys.getenv("BAP1_SCALE_MARK")
if (nzchar(focus)) marks <- intersect(marks,focus)
stopifnot(length(marks)>0L)
chromosomes <- c(mouse_autosomes,"chrX")

# 24e4.1  Recreate the arithmetic of the exact native BigWig sum ----
# The library multiplies a run's height by its clipped width in single
# precision and adds the products in double. Preserve that operation for
# the original quiet tiles and as a check on the whole-bin estimator.
native_sum <- function(x,query) {
  if (!nrow(query)) return(numeric())
  first <- findInterval(query$start,x$end)+1L
  last <- findInterval(query$end,x$start,left.open=TRUE)
  sizes <- last-first+1L
  stopifnot(all(sizes>=1L))
  rows <- rep(seq_along(sizes),sizes)
  idx <- rep(first-1L,sizes)+sequence(sizes)
  bp <- pmin(query$end[rows],x$end[idx])-pmax(query$start[rows],x$start[idx])
  stopifnot(all(bp>0L))
  as.numeric(rowsum(float32(x$value[idx]*bp),rows,reorder=FALSE))/50
}
read_runs <- function(path,chr,size) {
  r <- rtracklayer::import.bw(path,which=GenomicRanges::GRanges(chr,IRanges::IRanges(1L,size)))
  x <- data.table(start=IRanges::start(r)-1L,end=IRanges::end(r),value=r$score)
  broken <- which(x$start!=shift(x$end,fill=0L) | x$start%%50L!=0L |
                  (x$end%%50L!=0L & x$end!=size))
  if (length(broken)) {
    print(x[broken[1L]])
    stop("Off-grid runs in ",path)
  }
  stopifnot(tail(x$end,1L)==size)
  x
}
# Preserve repeated heights in a small frequency table instead of
# concatenating tens of millions of zeros per sample across chromosomes.
histogram <- function(x) {
  score <- unique(x)
  data.table(score,n=tabulate(match(x,score),nbins=length(score)))
}

# 24e4.2  Use two definitions of the right mask edge ----
# A half-open BED mask ends before base e. The lab routine also discards
# the bin containing e. Keeping both quantifies any effect on p99.
for (k in marks) {
  info <- tracks[mark==k][order(condition,replicate)]
  filtered <- readable_nonzero <- list()
  totals <- list()
  quiet <- if(k=="ub") matrix(NA_real_,nrow(tiles),nrow(info),
                      dimnames=list(NULL,sub(".bw$","",sub("H2AK119ub","",basename(info$path))))) else NULL
  for (chr in chromosomes) {
    length_bp <- sizes[V1==chr,V2]
    n <- ceiling(length_bp/50)
    # One chr5 mask row starts beyond mm10. It touches no bins.
    if (any(mask$chrom==chr & mask$start>=length_bp)) print(mask[chrom==chr & start>=length_bp])
    active <- mask[chrom==chr & start<length_bp]
    active[,start:=(start%/%50L)*50L]
    active[,end:=pmin(ceiling(end/50)*50L,length_bp)]
    intervals <- IRanges::reduce(IRanges::IRanges(active$start+1L,active$end))
    united <- data.table(start=IRanges::start(intervals)-1L,end=IRanges::end(intervals))
    inclusive <- overlap_bins(mask[chrom==chr,.(start,end=end+1L)],n)
    exclusive <- overlap_bins(united,n)
    if (chr!="chrX") {
      labels_chr <- readRDS(file.path(labels,paste0(chr,".rds")))
      readable <- labels_chr$lab<7L
      nonN <- round(labels_chr$rf*50)
    } else {
      readable <- rep(FALSE,n)
      nonN <- integer(n)
    }
    cumulative <- c(0L,cumsum(readable))
    profiles <- matrix(0,n,nrow(info))
    for (i in seq_len(nrow(info))) {
      x <- read_runs(info$path[i],chr,length_bp)
      nb <- ceiling(x$end/50L)-x$start%/%50L
      value <- rep(x$value,nb)
      profiles[,i] <- value
      # Each native interval contributes as many times as its number of
      # readable bins. A separate integral weights the final partial bin
      # by its physical width and pads with zeros out to 50 bases.
      n_read <- cumulative[ceiling(x$end/50L)+1L]-cumulative[x$start%/%50L+1L]
      padded <- value
      padded[n] <- value[n]*(length_bp-(n-1L)*50L)/50
      signal <- x$value*(x$end-x$start)
      totals[[paste(chr,i)]] <- data.table(track=info$track[i],chr,
          n_intervals=nrow(x),intervals_checked=sum(x$start<2e7),n_offgrid_ends=0L,
          exact_readable_total=sum(x$value*n_read*50),total_readable=sum(padded[readable]),
          total_all=sum(padded),T_nonN=sum(value*nonN),T_nonN25=sum(value[nonN>=25])*50,
          T_all=sum(signal),native_all=sum(float32(signal))/50,
          masked_native=sum(native_sum(x,united)),nonzero=sum(value>0))
      if (chr!="chrX")
        readable_nonzero[[paste(chr,i)]] <- cbind(track=info$track[i],
                                      histogram(float32(padded[readable & padded>0])))
      if (chr=="chr19") {
        if (i==1L) kb <- matrix(0,ceiling(n/20L),nrow(info),dimnames=list(NULL,info$track))
        kb[,i] <- colSums(matrix(c(padded,numeric(nrow(kb)*20-n)),nrow=20L))
      }
      if (k=="ub" && chr!="chrX") quiet[tiles$chrom==chr,i] <- native_sum(x,tiles[chrom==chr])
    }
    keep <- rowSums(profiles)>0L & !inclusive
    for (i in seq_len(nrow(info)))
      filtered[[paste(chr,i)]] <- cbind(track=info$track[i],histogram(profiles[keep,i]))
    cat(format(Sys.time()),k,chr,sum(keep),"kept under lab rule,",
        sum(!inclusive & exclusive),sum(inclusive & !exclusive),"mask-bin differences\n")
    rm(profiles)
    gc()
  }
  if (k=="ub") stopifnot(!anyNA(quiet))
  result <- list(track=info,totals=rbindlist(totals),quiet=quiet,kb=kb,
                 nonzero_readable=rbindlist(readable_nonzero),percentile_input=rbindlist(filtered))
  saveRDS(result,file.path(out,paste0("native_",k,".rds")))
  cat("Saved native",k,"checks in",out,"\n")
}
