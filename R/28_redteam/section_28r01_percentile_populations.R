# 28_redteam/section_28r01_percentile_populations.R
# Which 50 bp bins can set the apparent H2AK119ub scale?
# Unit    a mouse 50 bp interval with its mask, control class and twelve adult plotted values
# Inputs  02b signal files, 22a labels, 24e1 BigWig key, lab mask and PI full-peak gain BED
# Outputs 28_redteam/tables/bins/*.rds and percentile_counts.tsv
# From research/R in mariner_env run
# Rscript 28_redteam/section_28r01_percentile_populations.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/measurements.R")
source("22_ubiquitin/bin_annotations.R")
source("28_redteam/gain_window.R")
out <- gain_results
dir.create(file.path(out,"bins"),recursive=TRUE,showWarnings=FALSE)
work <- Sys.getenv("BAP1_WORK","/data2/codex/work")
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
repos <- Sys.getenv("BAP1_REPOS","/data2/codex/repos")
label_dir <- "22_ubiquitin/tables/labels"
tracks <- fread("24_scale/tables/trace/version_hashes.tsv",colClasses=list(character="date"))
manual <- fread(file.path(repos,"mariner_hi-c/lab/pipeline-scripts/media_normalization/manual.mask.ultimate.bed"),
                header=FALSE,select=1:3,col.names=c("chrom","start","end"))
gain <- full_peak_bed(file.path(repos,"early-modality/data/PI/adult/K119ub_fullpeak_up.bed"))
lengths <- fread(file.path(work,"reference_data/mm10.fa.fai"),header=FALSE)
print(tracks[,.(lib,srr,genotype,date)])
stopifnot(nrow(tracks)==12L,!anyDuplicated(tracks$lib))

# 28r01.1  Recover the laboratory population, including chrX ----
# The autosomal profiles already exist in 02b. The separate X profile
# has zero in every gap and one BigWig score in each touched 50 bp bin.
x_bins <- function(path,bp) {
  query <- GenomicRanges::GRanges("chrX",IRanges::IRanges(1L,bp))
  x <- rtracklayer::import.bw(path,which=query)
  first <- (IRanges::start(x)-1L)%/%50L
  width <- (IRanges::end(x)-1L)%/%50L-first+1L
  y <- numeric(ceiling(bp/50))
  y[rep(first,width)+sequence(width)] <- rep(x$score,width)
  y
}

# 28r01.2  Preserve how often each height occurs on each support ----
# In the historical masks the bin containing the right BED endpoint
# counts too. Adding one base before the half-open overlap implements it.
# Code 8 denotes X and 7 unreadable autosomal bins. Neither contributes
# to the autosomal denominator. Both may enter the lab percentile.
conditions <- function(chr,n) {
  masked <- overlap_bins(manual[chrom==chr,.(start,end=end+1L)],n)
  # Use BAP1_GAIN_END=half_open with workbook starts for the exact
  # interval [workbook start - 1 - 1000, workbook end + 1000).
  right_extension <- if (gain_window=="historical") 1001L else 1000L
  up <- overlap_bins(gain[chrom==chr,.(start=pmax(0L,start-1000L),end=end+right_extension)],n)
  lab <- if (chr=="chrX") rep(8L,n) else readRDS(file.path(label_dir,paste0(chr,".rds")))$lab
  stopifnot(length(lab)==n)
  data.table(lab,masked,up)
}
# A reproducible compression of each track. No position contributes to
# more than one cell. Within each cell all four attributes agree.
height_counts <- function(value,cells) {
  heights <- unique(value)
  k <- length(heights)
  id <- match(value,heights)+k*(cells$lab+9L*cells$masked+18L*cells$up)
  freq <- tabulate(id,nbins=36L*k)
  used <- which(freq>0L)
  group <- (used-1L)%/%k
  data.table(height=heights[(used-1L)%%k+1L],lab=group%%9L,
             masked=group%/%9L%%2L==1L,up=group>=18L,bins=freq[used])
}

# 28r01.3  Drop only intervals that are zero in all twelve libraries ----
# Keep an individual zero when any *other* library has signal. Pooled
# totals in 28r02 still include every readable bin because other zeros
# add no mass. At chr1 inspect a specific bin in 'cells' and 'values'.
counts <- list()
chromosomes <- c(mouse_autosomes,"chrX")
focus <- Sys.getenv("BAP1_GRID_CHROMOSOMES")
if (nzchar(focus)) chromosomes <- intersect(chromosomes,strsplit(focus,",",fixed=TRUE)[[1]])
for (chr in chromosomes) {
  size <- lengths[V1==chr,V2]
  n <- ceiling(size/50)
  cells <- conditions(chr,n)
  values <- vapply(seq_len(nrow(tracks)),function(i) {
    if (chr=="chrX") x_bins(tracks$plotted[i],size) else read_track(chr,tracks$track[i],bins)
  },numeric(n))
  colnames(values) <- tracks$lib
  stopifnot(all(values>=0))
  present <- rowSums(values)>0
  if (chr=="chr1") {
    ix <- head(which(cells$up & present))
    print(cbind(data.table(bin0=ix-1L),cells[ix],values[ix,]))
  }
  union_cells <- cells[present]
  height <- rbindlist(lapply(seq_len(ncol(values)),function(i) {
    h <- height_counts(values[present,i],union_cells)
    h[,lib:=tracks$lib[i]]
  }))
  stopifnot(all(height[,sum(bins),by=lib]$V1==sum(present)))
  counts[[chr]] <- data.table(chrom=chr,n=n,union=sum(present),masked=sum(present & cells$masked),
        lab_set=sum(present & !cells$masked),readable=sum(cells$lab<7L),
        readable_union=sum(present & cells$lab<7L),gain_union=sum(present & cells$lab<7L & cells$up))
  saveRDS(list(distribution=height,counts=counts[[chr]]),file.path(out,"bins",paste0(chr,".rds")))
  cat(chr,n,"bins,",sum(present),"with signal and",nrow(height),"joint counts\n")
}
if (length(chromosomes)==20L) {
  all_bins <- rbindlist(counts)
  print(all_bins[,lapply(.SD,sum),.SDcols=-"chrom"])
  fwrite(all_bins,file.path(out,"percentile_counts.tsv"),sep="\t")
}
cat("Saved height frequencies under",out,"\n")
