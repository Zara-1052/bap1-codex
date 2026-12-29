# 26_igg/signal_integral.R
# Shared coverage readers for the IgG checks. Inputs use mm10 BED
# coordinates. Genomic integrals are in BigWig units times base pairs.
source("shared/formats.R")
source("22_ubiquitin/bin_annotations.R")
bw_reader <- reticulate::import("pyBigWig",convert=FALSE)
np <- reticulate::import("numpy",convert=FALSE)

igg_paths <- function() {
  folder <- file.path(Sys.getenv("BAP1_REPOS","/data2/codex/repos"),"new/igv")
  tags <- paste0("IgGnegCtrl",1:2)
  setNames(file.path(folder,paste0(tags,".bw")),tags)
}
ub_paths <- function() {
  folder <- Sys.getenv("BAP1_PLOT_DIR","/data/rs_256/genomewide_plots")
  tags <- paste0("H2AK119ub",rep(c("Ctrl","Mut"),each=6L),1:6)
  setNames(file.path(folder,paste0(tags,".bw")),tags)
}
# Use the archive's sequential double sum so a later subtraction near
# a high pileup uses the identical precision. Each segment between
# consecutive interval ends is flat up to the next covered base.
coverage_curve <- function(d) {
  last <- nrow(d)
  if (!last || any(d$start>=d$end) || any(d$start[-1L]<d$end[-last]))
    stop("Expected ordered non-overlapping signal intervals")
  area <- (d$end-d$start)*d$value
  total <- as.numeric(reticulate::py_to_r(np$cumsum(area,dtype="float64")))
  list(start=d$start,end=d$end,value=d$value,before=total-area,after=total)
}
# F(position) contains the total area in [0,position). Use the right
# endpoint when adjacent intervals meet. Missing sequence is zero.
at_boundary <- function(d,position) {
  previous <- findInterval(position,d$start)
  y <- numeric(length(position))
  keep <- which(previous>0L)
  index <- previous[keep]
  y[keep] <- d$after[index]
  cut <- which(position[keep]<d$end[index])
  i <- index[cut]
  # Interpolate on the same end-value grid as the source. Computing
  # area with raw heights instead is equivalent in exact arithmetic.
  slope <- (d$after[i]-d$before[i])/(d$end[i]-d$start[i])
  y[keep[cut]] <- d$before[i]+(position[keep[cut]]-d$start[i])*slope
  y
}
window_area <- function(d,start,end) {
  if (any(start>end)) stop("Reversed interval")
  at_boundary(d,end)-at_boundary(d,start)
}
chromosome_curve <- function(path,chr) coverage_curve(read_bigwig(path,chr))
quiet_grid <- function(path,chr,n) diff(at_boundary(chromosome_curve(path,chr),(0:n)*50))

# The lab reference is hard-masked. Only N/n is omitted. Do not
# silently discard other letters, and keep partial final bases.
readable_bases <- function(fasta,chr,start,end) {
  n <- file.path(fasta)
  reader <- Rsamtools::FaFile(n)
  starts <- seq.int(as.integer(start),as.integer(end)-1L,by=5000000L)
  blocks <- vapply(starts,function(left) {
    right <- min(as.numeric(end),left+5000000L)
    region <- GenomicRanges::GRanges(chr,IRanges::IRanges(left+1L,right))
    sequence <- Rsamtools::scanFa(reader,param=region)
    stopifnot(Biostrings::width(sequence)==right-left)
    right-left-sum(Biostrings::letterFrequency(sequence,"N"))
  },numeric(1L))
  sum(blocks)
}
