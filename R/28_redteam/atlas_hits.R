# 28_redteam/atlas_hits.R
# Both inputs use BED-like [start,end). Convert to indexed, closed
# ranges once. For each overlap, count all earlier starts between the
# hit and the element's right edge to flag the old 50- or 60-row cap.
element_hits <- function(elements,cre,limit) {
  ranges <- function(x) GenomicRanges::GRanges(x$chrom,IRanges::IRanges(x$start+1L,x$end))
  hits <- GenomicRanges::findOverlaps(ranges(elements),ranges(cre),ignore.strand=TRUE)
  q <- S4Vectors::queryHits(hits)
  r <- S4Vectors::subjectHits(hits)
  result <- data.table(id=elements$id[q],chrom=elements$chrom[q],
         start=elements$start[q],end=elements$end[q],cre_row=r,peak=cre$peak[r],
         cre_start=cre$start[r],cre_end=cre$end[r],bp=pmin(elements$end[q],cre$end[r])-pmax(elements$start[q],cre$start[r]))
  result[,back:={
    starts <- sort(cre$start[cre$chrom==.BY$chrom])
    if (anyDuplicated(starts)) stop("Examine tied starts on ",.BY$chrom)
    findInterval(end-1L,starts)-match(cre_start,starts)+1L
  },by=chrom]
  stopifnot(all(result$bp>0L),all(result$back>0L))
  result[,within_cap:=back<=limit]
  result
}
