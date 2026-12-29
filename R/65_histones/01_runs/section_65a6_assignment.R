# 65_histones/01_runs/section_65a6_assignment.R
# At the same coordinates, which reads and paired observations really contribute?
# Unit    One sequenced end or paired observation per eligible P12 H2AK119ub interval.
# Inputs  65a BAMs, 65a3 full and recentered coordinates using 65a4 measured summits.
# Outputs 65_histones/01_runs/early_ub/paired/<sample>.rds for the four-way comparison.
# From research/R in mariner_env run   Rscript 65_histones/01_runs/section_65a6_assignment.R

suppressPackageStartupMessages({library(GenomicRanges);library(GenomicAlignments);library(Rsamtools)})
folder <- "65_histones/01_runs/early_ub"
out <- file.path(folder,"paired")
dir.create(out,showWarnings=FALSE)
samples <- read.delim(file.path(folder,"samples.tsv"))
full <- read.delim(file.path(folder,"direct/full_filter.tsv.gz"))
summit <- read.delim(file.path(folder,"direct/summit_windows.tsv.gz"))
selected <- Sys.getenv("HISTONE_LIBRARY","")
if (nzchar(selected)) {
  ids <- strsplit(selected,",",fixed=TRUE)[[1]]
  stopifnot(all(ids %in% samples$SampleID))
  samples <- samples[match(ids,samples$SampleID),]
}
data.table::setDTthreads(1L)

# 1. The package counts pairs on closed intervals. Remove bases
# belonging to multiple regions, then retain a pair only if its
# aligned ends identify exactly one feature. A pair can contribute
# once even when both mates hit. Record the ambiguous pairs too.
unique_parts <- function(regions) {
  features <- with(regions,GRanges(chr,IRanges(start,end)))
  parts <- GenomicRanges::disjoin(features,ignore.strand=TRUE)
  h <- GenomicRanges::findOverlaps(features,parts,ignore.strand=TRUE)
  index <- S4Vectors::subjectHits(h)
  keep <- S4Vectors::countSubjectHits(h)[index]==1L
  split(parts[index[keep]],factor(S4Vectors::queryHits(h)[keep],levels=seq_along(features)))
}
areas <- list(full=unique_parts(full),summit=unique_parts(summit))
print(lapply(areas,length))
paired_hits <- function(regions,reads) {
  h <- GenomicRanges::findOverlaps(regions,reads,ignore.strand=TRUE)
  degree <- S4Vectors::countSubjectHits(h)
  unique <- degree[S4Vectors::subjectHits(h)]==1L
  c(tabulate(S4Vectors::queryHits(h)[unique],nbins=length(regions)),
    sum(degree>1L),sum(degree==0L))
}

# 2. To separate geometry and read unit, also score each 125 bp
# extension against the summit windows. The full-region equivalent
# was measured directly in 65a4. Test all hits as in that section.
extended <- function(reads) {
  a <- GenomicAlignments::first(reads)
  b <- GenomicAlignments::last(reads)
  five_prime <- function(d) {
    s <- start(d)-1L
    reverse <- as.character(strand(d))=="-"
    s[reverse] <- end(d)[reverse]-125L
    GRanges(seqnames(d),IRanges(s+1L,width=125L))
  }
  c(five_prime(a),five_prime(b))
}
intervals <- with(summit,GRanges(chr,IRanges(start+1L,end)))

# 3. Read primary aligned pairs at MAPQ >=15 using the same
# indexed BAMs. Retain marked duplicates and ignore strand.
count_pairs <- function(path,id) {
  source <- Rsamtools::BamFile(path,asMates=TRUE,yieldSize=300000L)
  open(source)
  on.exit(close(source))
  param <- Rsamtools::ScanBamParam(flag=Rsamtools::scanBamFlag(isDuplicate=NA),mapqFilter=15L)
  n <- 0
  whole <- integer(nrow(full)+2L)
  centered <- integer(nrow(summit)+2L)
  mates <- integer(nrow(summit))
  repeat {
    reads <- GenomicAlignments::readGAlignmentPairs(source,param=param)
    if (!length(reads)) break
    n <- n+length(reads)
    whole <- whole+paired_hits(areas$full,reads)
    centered <- centered+paired_hits(areas$summit,reads)
    mates <- mates+GenomicRanges::countOverlaps(intervals,extended(reads),ignore.strand=TRUE)
    if (n==length(reads)) cat(id,"first block",n,"paired observations\n")
  }
  stopifnot(sum(whole)==n,sum(centered)==n)
  list(sample=id,paired=n,full_pairs=head(whole,-2L),summit_pairs=head(centered,-2L),summit_reads=mates,
      full_multiple=tail(whole,2L)[1],full_none=tail(whole,1L),
      summit_multiple=tail(centered,2L)[1],summit_none=tail(centered,1L))
}
for (i in seq_len(nrow(samples))) {
  id <- samples$SampleID[i]
  cat(format(Sys.time(),tz="UTC"),"assigning",id,"\n")
  result <- count_pairs(samples$bamReads[i],id)
  cat(result$paired,"pairs,",sum(result$full_pairs),"assigned at original widths,",
      sum(result$summit_pairs),"in summit windows\n")
  saveRDS(result,file.path(out,paste0(id,".rds")))
}
cat("Saved paired observations in",out,"\n")
