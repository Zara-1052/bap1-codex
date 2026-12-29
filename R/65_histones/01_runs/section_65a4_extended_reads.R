# 65_histones/01_runs/section_65a4_extended_reads.R
# Can the full-peak measurements be reconstructed from the individual 5′ ends?
# Unit    One primary P12 H2AK119ub alignment at MAPQ 15 or greater.
# Inputs  65a sorted BAMs, 65a initial consensus and the 125 bp package setting.
# Outputs 65_histones/01_runs/early_ub/extended/<sample>.rds and QC beside it.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65a4_extended_reads.R

suppressPackageStartupMessages({library(Rsamtools);library(GenomicAlignments)})
source("shared/precision.R")
folder <- "65_histones/01_runs/early_ub"
out <- file.path(folder,"extended")
dir.create(out,showWarnings=FALSE)
samples <- read.delim(file.path(folder,"samples.tsv"))
selected <- Sys.getenv("HISTONE_LIBRARY","")
if (nzchar(selected)) {
  ids <- strsplit(selected,",",fixed=TRUE)[[1]]
  stopifnot(all(ids %in% samples$SampleID))
  samples <- samples[match(ids,samples$SampleID),]
}
initial <- readRDS(file.path(folder,"initial.rds"))
width <- initial$config$fragmentSize
minimum <- 15L
data.table::setDTthreads(1L)

# 1. Map nonoverlapping peak intervals to separate numerical
# chromosome ranges. Both endpoints are copied from BED, so the
# C++ count's [start,end) region has end minus start positions.
regions <- data.frame(chr=initial$chrmap[initial$binding[,1]],
                      start=initial$binding[,2],end=initial$binding[,3])
n <- nrow(regions)
base <- match(regions$chr,initial$chrmap)*2^28
left <- regions$start+base
right <- regions$end+base
stopifnot(width==125L,all(right>left),all(head(right,-1L)<=tail(left,-1L)),!anyNA(base))
print(head(regions))

# 2. For each alignment extend its 5′ coordinate 125 bases toward
# the other end of the molecule. Record each overlap once per
# peak. Clip the extension to that peak for measuring coverage.
overlaps <- function(start,end) {
  first <- findInterval(start,right)
  last <- findInterval(end,left,left.open=TRUE)
  length <- last-first
  index <- rep(seq_along(length),length)
  region <- first[index]+sequence(length)
  data.frame(region,begin=as.integer(pmax(0,start[index]-left[region])),
             finish=as.integer(pmin(end[index],right[region])-left[region]))
}
summarize_coverage <- function(hits) {
  index <- split(seq_len(nrow(hits)),factor(hits$region,levels=seq_len(n)))
  by_peak <- vapply(seq_len(n),function(i) {
    rows <- index[[i]]
    w <- regions$end[i]-regions$start[i]
    # Each begin adds coverage, each exclusive finish removes it.
    delta <- tabulate(hits$begin[rows]+1L,nbins=w)-tabulate(hits$finish[rows]+1L,nbins=w)
    depth <- cumsum(delta)
    peak <- which(depth==max(depth))
    summit <- regions$start[i]+(peak[1L]+tail(peak,1L)-2L)%/%2L
    c(counts=length(rows),summits=summit,heights=max(depth))
  },numeric(3))
  as.data.frame(t(by_peak))
}

# 3. All eight BAMs are paired and coordinate sorted. The two
# mates contribute independently to this pass. Check flag classes,
# chromosome, mate order and the library denominator before use.
measure <- function(row) {
  stream <- Rsamtools::BamFile(row$bamReads,yieldSize=250000L)
  open(stream)
  on.exit(close(stream))
  params <- Rsamtools::ScanBamParam(what=c("rname","pos","flag","mapq","qwidth","cigar","mrnm"))
  qc <- c(records=0,unmapped=0,secondary=0,supplementary=0,duplicate=0,paired=0,proper=0,
          r1=0,r2=0,different_chr=0,q15=0,q15_read1=0,q15_nonM=0)
  observed <- list()
  repeat {
    d <- Rsamtools::scanBam(stream,param=params)[[1L]]
    if (!length(d$pos)) break
    flag <- function(mask) bitwAnd(d$flag,mask)>0L
    pass <- d$mapq>=minimum
    qc <- qc+c(length(pass),sum(flag(4L)),sum(flag(256L)),sum(flag(2048L)),
       sum(flag(1024L)),sum(flag(1L)),sum(flag(2L)),sum(flag(64L)),sum(flag(128L)),
       sum(d$mrnm!=d$rname,na.rm=TRUE),sum(pass),sum(pass & flag(64L)),
       sum(pass & d$rname!="chrM"))
    chr <- match(as.character(d$rname),initial$chrmap)
    use <- which(pass & !is.na(chr) & !flag(4L+256L+2048L))
    rev <- flag(16L)[use]
    pos <- d$pos[use]-1L+chr[use]*2^28
    end <- pos+GenomicAlignments::cigarWidthAlongReferenceSpace(d$cigar[use])
    start <- ifelse(rev,end-width,pos)
    observed[[length(observed)+1L]] <- overlaps(start,start+width)
  }
  stopifnot(qc["proper"]==qc["records"],qc["r1"]==qc["r2"])
  hits <- data.table::rbindlist(observed)
  summary <- summarize_coverage(hits)
  list(regions=regions,library=row$library,measurement=summary,qc=qc)
}
for (i in seq_len(nrow(samples))) {
  label <- samples$SampleID[i]
  cat(format(Sys.time(),tz="UTC"),"extending",label,"\n")
  result <- measure(samples[i,])
  print(result$qc)
  print(head(result$measurement))
  saveRDS(result,file.path(out,paste0(label,".rds")))
  write_precise(data.frame(sample=label,as.list(result$qc)),file.path(out,paste0(label,".tsv")))
}
cat("Saved direct alignment measurements under",out,"\n")
