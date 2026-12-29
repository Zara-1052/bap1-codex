# 76_tet_controls/window_weights.R
# Match censored windows before choosing between equal regions and
# equal site occurrences. Adjacent anchors can share a measured site.
source("76_tet_controls/measurement_choices.R")
technical_windows <- function(groups,chr) {
  bodies <- groups$bodies[groups$bodies$chrom==chr, ]
  peaks <- groups$anchors[groups$anchors$chrom==chr, ]
  around <- function(radius) data.frame(group=peaks$group,
      start=peaks$center-radius,end=peaks$center+radius+1L)
  body <- bodies[c("group","start","end")]
  rows <- rbind(body,around(200L),around(500L),around(2000L))
  list(intervals=rows,body=seq_len(nrow(body)),core=seq_len(nrow(peaks))+nrow(body),
       inner=seq_len(nrow(peaks))+nrow(body)+nrow(peaks),
       outer=seq_len(nrow(peaks))+nrow(body)+2L*nrow(peaks))
}
# A site-weighted numerator sums all measurements over intervals.
# A region-weighted numerator sums interval means. The first divides
# by the number of site occurrences and the second by regions later.
grouped_windows <- function(pos,signals,windows) {
  q <- windows$intervals
  stopifnot(nrow(signals)==length(pos),!is.unsorted(pos),all(is.finite(signals)))
  total <- region_totals(pos,signals,q$start,q$end)
  record <- cbind(n=total$n,total$sums)
  body <- record[windows$body, ,drop=FALSE]
  core <- record[windows$core, ,drop=FALSE]
  flank <- record[windows$outer, ,drop=FALSE]-record[windows$inner, ,drop=FALSE]
  paired <- core[,"n"]>0 & flank[,"n"]>0
  counts <- list(bodies=as.integer(body[,"n"]),cores=as.integer(core[,"n"]),
                 flanks=as.integer(flank[,"n"]),pairs=sum(paired))
  group <- function(x,ids,valid,name) {
    if (!any(valid)) return(NULL)
    x <- x[valid, ,drop=FALSE]
    category <- q$group[ids[valid]]
    by_class <- function(y,weight) {
      summed <- rowsum(y,category)
      elements <- tabulate(match(category,rownames(summed)),nbins=nrow(summed))
      data.frame(group=rownames(summed),summed,elements,weight,window=name,row.names=NULL)
    }
    average <- x
    average[,-1L] <- x[,-1L,drop=FALSE]/x[,"n"]
    rbind(by_class(x,"site"),by_class(average,"region"))
  }
  summaries <- dplyr::bind_rows(group(body,windows$body,body[,"n"]>0,"body"),
                     group(core,windows$core,paired,"core"),group(flank,windows$core,paired,"flank"))
  list(rows=summaries,counts=counts)
}
