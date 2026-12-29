# 29_polycomb/consensus_intervals.R
# Return the merged half-open intervals supported by at least the
# requested number of different peak files and spanning 150 bases.
joint_spans <- function(x) {
  x <- x[order(chrom,start,end)]
  x[,block:=cumsum(start>shift(cummax(end),fill=-1L)),by=chrom]
  x[,.(start=min(start),end=max(end)),by=.(chrom,block)][,.(chrom,start,end)]
}
shared_bases <- function(beds,required=2L) {
  x <- rbindlist(lapply(beds,joint_spans))
  endpoints <- rbind(x[,.(chrom,position=start,change=1L)],
                     x[,.(chrom,position=end,change=-1L)])
  steps <- endpoints[,.(change=sum(change)),by=.(chrom,position)][order(chrom,position)]
  steps[,support:=cumsum(change),by=chrom]
  steps[,after:=shift(position,type="lead"),by=chrom]
  stopifnot(all(steps$support>=0L),all(steps[is.na(after),support]==0L))
  spans <- joint_spans(steps[support>=required,.(chrom,start=position,end=after)])
  spans[end-start>=150L]
}

