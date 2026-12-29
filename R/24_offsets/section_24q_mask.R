# 24_offsets/section_24q_mask.R
# Which parts of mm10 could receive signal on the laboratory reference?
# Unit is one base, then one 50 bp bin. The final bin may be partial.
# Inputs are the hard-masked Bowtie 2 FASTA, manual mask and 22a labels.
# Outputs are tables/mask/chr*.rds and tables/mask_counts.tsv.
# Working directory is research/R
# Rscript 24_offsets/section_24q_mask.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
reference <- "/home/ubuntu/cutruntools/assemblies/chrom.mm10/mm10.fa"
manual <- "/media/rs_256/normalization/master_files/manual.mask.ultimate.bed"
out <- "24_offsets/tables"
labels <- "22_ubiquitin/tables/labels"
dir.create(file.path(out,"mask"),showWarnings=FALSE,recursive=TRUE)
lengths <- fread(paste0(reference,".fai"),header=FALSE,select=1:2,col.names=c("chrom","length"))
mask <- fread(manual,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
chromosomes <- c(mouse_autosomes,"chrX")

# 24q.1  Recover uninterrupted hard-mask runs from the actual sequence ----
# Each run begins at a transition into N and stops immediately before
# the next non-N base. Carry a run across 5 Mb chunk boundaries.
hard_mask <- function(path,chr,size) {
  interval <- GenomicRanges::GRanges(chr,IRanges::IRanges(1L,size))
  sequence <- Rsamtools::scanFa(path,param=interval)[[1L]]
  bases <- charToRaw(as.character(sequence))
  stopifnot(length(bases)==size)
  non_n <- integer(ceiling(size/50L))
  before <- FALSE
  starts <- ends <- list()
  for (left in seq.int(1L,size,by=5000000L)) {
    right <- min(left+4999999L,size)
    y <- bases[left:right]
    is_n <- y==charToRaw("N") | y==charToRaw("n")
    change <- diff(as.integer(c(before,is_n)))
    starts[[length(starts)+1L]] <- left-2L+which(change>0L)
    ends[[length(ends)+1L]] <- left-2L+which(change<0L)
    before <- tail(is_n,1L)
    # Pad the last incomplete bin with unavailable positions.
    accessible <- c(!is_n,rep(FALSE,(-length(is_n))%%50L))
    non_n[ceiling(left/50):ceiling(right/50)] <- colSums(matrix(accessible,nrow=50L))
  }
  runs <- data.table(start=unlist(starts),end=c(unlist(ends),if (before) size))
  stopifnot(sum(runs$end-runs$start)+sum(non_n)==size,all(runs$end>runs$start))
  list(runs=runs,non_n=non_n)
}

# 24q.2  Keep each denominator explicit ----
# The historical normalization removes the 50 bp bin containing the
# BED end as well as bins touched by [start,end). It also includes chrX
# in the percentile but excludes chrX from the autosomal totals.
records <- list()
for (chr in chromosomes) {
  size <- lengths[chrom==chr,length]
  n <- ceiling(size/50L)
  hard <- hard_mask(reference,chr,size)
  x <- mask[chrom==chr]
  if (any(x$start>=size)) print(x[start>=size])
  inclusive <- overlap_bins(x[,.(start,end=end+1L)],n)
  half_open <- overlap_bins(x,n)
  if (chr!="chrX") {
    original <- readRDS(file.path(labels,paste0(chr,".rds")))
    stopifnot(all(round(original$rf*50)==hard$non_n))
    opus <- original$lab<7L
  } else {
    opus <- rep(FALSE,n)
  }
  records[[chr]] <- data.table(chrom=chr,length=size,bins=n,nonN_bases=sum(hard$non_n),
    readable=sum(hard$non_n>=25L),n_bases=sum(hard$runs$end-hard$runs$start),runs=nrow(hard$runs),
    masked=sum(inclusive),exclusive=sum(half_open),extra=sum(inclusive & !half_open),
    opus_autosomal=sum(opus))
  result <- list(length=size,n=n,non_n=as.raw(hard$non_n),runs=hard$runs,
                 inclusive=inclusive,half_open=half_open,opus=opus)
  saveRDS(result,file.path(out,"mask",paste0(chr,".rds")))
  print(records[[chr]])
}
write_precise(rbindlist(records),file.path(out,"mask_counts.tsv"))
cat("Saved hard-mask intervals and read counts in",out,"\n")

