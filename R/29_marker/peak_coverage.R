# 29_marker/peak_coverage.R
# Add support to the actual RefSeq intervals. Each query spans a merged
# transcript union. Distinct peaks in a track must be disjoint.
source("29_coding/gene_regions.R")
source("29_polycomb/consensus_intervals.R")
mark_files <- c(adult="K27me3",ac="K27ac",ub="K119ub",ub4="K119ub")
genotypes <- c("ctrl","mut")

# BED bases [a,b) become [a+1,b] only for GenomicRanges in matches().
# Divide shared bases by the entire historical interval, even if some
# of those bases are hidden by the laboratory alignment reference.
covered_loci <- function(regions,peaks,tag) {
  if (anyDuplicated(peaks,by=coordinates) || any(touching(peaks,peaks)!=1L)) {
    print(head(peaks[touching(peaks,peaks)!=1L]))
    stop("Overlapping peaks in ",tag)
  }
  pairs <- matches(regions,peaks)
  i <- pairs$i
  j <- pairs$j
  width <- pmin(regions$end[i],peaks$end[j])-pmax(regions$start[i],peaks$start[j])
  covered <- numeric(nrow(regions))
  covered[unique(i)] <- as.numeric(rowsum(width,i,reorder=FALSE))
  n <- tabulate(i,nbins=nrow(regions))
  stopifnot(all(width>0L),all(covered<=regions$gene_bp),all((covered>0)==(n>0)))
  answer <- data.table(bp=as.integer(covered),fraction=covered/regions$gene_bp,number=n,any=n>0L)
  setnames(answer,paste(tag,names(answer),sep="_"))
  answer
}

# Summarize three tracks on each locus. Low coverage means that each
# mark individually covers under a tenth. Their union could cover more.
three_marks <- function(x,tag,tracks) {
  n <- rowSums(x[,paste0(tracks,"_any"),with=FALSE])
  fractions <- x[,paste0(tracks,"_fraction"),with=FALSE]
  out <- data.table(none=n==0L,all=n==3L,all_below_10pct=do.call(pmax,fractions)<.1)
  setnames(out,paste(tag,names(out),sep="_"))
  out
}

# Test both endpoints. Intersecting a posted peak does not establish
# that its endpoints were recovered by a particular library selection.
posted <- function(test,archive) {
  stopifnot(!anyDuplicated(archive,by=coordinates),!anyDuplicated(test,by=coordinates))
  !is.na(archive[test,on=coordinates,which=TRUE])
}
read_panel <- function(roster,tag,gt) {
  p <- roster[mark==tag & group==gt][order(Replicate)]
  stopifnot(nrow(p)>0L,uniqueN(p$consensus)==1L,!anyDuplicated(p$Replicate))
  list(records=p,libraries=lapply(p$Peaks,read_intervals),
       archived=read_intervals(p$consensus[1L])[order(chrom,start,end)])
}
