# 64_atac/peak_intervals.R
# Files in this part use zero-based half-open mm10 coordinates.
# Retain chromosome, both ends and a library ID wherever relevant.
bed_fields <- c("chr","start","end")
read_bed <- function(path,with_name=FALSE) {
  n <- if (with_name) 4L else 3L
  x <- data.table::fread(path,header=FALSE,select=seq_len(n),data.table=FALSE)
  names(x) <- c(bed_fields,if (with_name) "name")
  if (any(x$end<=x$start)) {
    print(head(x[x$end<=x$start,]))
    stop("Nonpositive interval in ",path)
  }
  x
}
bed_key <- function(d) paste(d$chr,d$start,d$end,sep=":")
bed_ranges <- function(d) GenomicRanges::GRanges(d$chr,IRanges::IRanges(d$start+1L,d$end))

# Partial subtraction can split a single called peak into disjoint
# intervals. Keep its original name and score on every surviving piece.
subtract_mask <- function(peaks,blacklist) {
  hit <- GenomicRanges::findOverlaps(bed_ranges(peaks),bed_ranges(blacklist),ignore.strand=TRUE)
  i <- S4Vectors::queryHits(hit)
  j <- S4Vectors::subjectHits(hit)
  uncut <- peaks[!seq_len(nrow(peaks)) %in% i,]
  groups <- split(j,i)
  trimmed <- lapply(names(groups),function(id) {
    row <- peaks[as.integer(id),]
    overlap <- blacklist[groups[[id]],]
    pieces <- IRanges::setdiff(IRanges::IRanges(row$start+1L,row$end),
                               IRanges::IRanges(overlap$start+1L,overlap$end))
    if (!length(pieces)) return(NULL)
    x <- row[rep(1L,length(pieces)),]
    x$start <- IRanges::start(pieces)-1L
    x$end <- IRanges::end(pieces)
    x
  })
  partial <- rbind(uncut,do.call(rbind,trimmed))
  list(whole=uncut,partial=partial[order(partial$chr,partial$start,partial$end,method="radix"),],
       touched=sort(unique(i)))
}

# Merge overlapping or touching BED intervals. Preserve a record of
# how many distinct input samples touched the union. Continuous runs
# ending at a shared boundary prevent artificial one-base gaps.
union_extent <- function(x,by_sample=FALSE) {
  d <- data.table::as.data.table(x)
  data.table::setorder(d,chr,start,end)
  d[,previous:=data.table::shift(cummax(end),fill=-1L),by=chr]
  d[,block:=cumsum(start>previous)]
  z <- d[,.(chr=chr[1],start=start[1],end=max(end)),by=block]
  if (by_sample) {
    keep <- !duplicated(d,by=c("block","sample"))
    z$files <- tabulate(d$block[keep],nbins=nrow(z))
  }
  z[,block:=NULL]
  as.data.frame(z)
}

# Multi-file coverage counts a given file at most once per base.
# Merge within file first. A BED start adds one and its exclusive
# end removes one before observing the interval up to the next edge.
shared_bases <- function(beds,minimum=2L) {
  parts <- lapply(beds,function(d) union_extent(d[bed_fields]))
  all <- data.table::rbindlist(parts,use.names=TRUE)
  changes <- data.table::data.table(chr=rep(all$chr,2L),at=c(all$start,all$end),
                                    increment=rep(c(1L,-1L),each=nrow(all)))
  x <- changes[,.(change=sum(increment)),keyby=.(chr,at)]
  x[,coverage:=cumsum(change),by=chr]
  x[,end:=data.table::shift(at,type="lead"),by=chr]
  stopifnot(all(x$coverage>=0L),all(x$coverage<=length(beds)),all(x$coverage[is.na(x$end)]==0L))
  accepted <- x[coverage>=minimum,.(chr,start=at,end)]
  union_extent(accepted)
}
