# 63_chromatin_identity/mate_endpoints.R
# An independent count using both observed alignment endpoints.
# It neither requires SAM proper-pair status nor removes duplicate flags.
# A short fragment is counted once per orientation or once per endpoint pair.
alignment_pair <- function(path,left,right) {
  x <- scan_interval(path,"chr14",left,right,c("qname","flag","mapq","pos","cigar"))
  # Exclude unmapped read or mate, secondary, failed QC and supplementary.
  eligible <- which(bitwAnd(x$flag,2828L)==0L & bitwAnd(x$flag,1L)!=0L)
  names <- x$qname[eligible]
  repeated <- names[duplicated(names)]
  too_many <- repeated[duplicated(repeated)]
  if (length(too_many)) stop("More than two primary alignments ",too_many[1]," in ",path)
  end <- x$pos-1L+GenomicAlignments::cigarWidthAlongReferenceSpace(x$cigar)
  second <- which(duplicated(names))
  first <- match(names[second],names)
  a <- eligible[first]
  b <- eligible[second]
  r1 <- ifelse(bitwAnd(x$flag[a],64L)>0L,a,b)
  left <- pmin(x$pos[a],x$pos[b])-1L
  right <- pmax(end[a],end[b])
  keep <- x$mapq[a]>=30L & x$mapq[b]>=30L & right-left>=1L & right-left<=2000L
  data.frame(start=left[keep],end=right[keep],reverse=bitwAnd(x$flag[r1[keep]],16L)>0L)
}
count_endpoints <- function(d) {
  c(raw=nrow(d),ns=nrow(unique(d[c("start","end")])),st=nrow(unique(d)))
}
count_both_windows <- function(path) {
  pairs <- alignment_pair(path,31243400L-2500L,31267400L+2500L)
  midpoint <- (pairs$start+pairs$end)%/%2L
  counts <- vapply(1:4,function(i) {
    inside <- midpoint>=locus_windows$start[i] & midpoint<locus_windows$end[i]
    count_endpoints(pairs[inside,])
  },numeric(3))
  colnames(counts) <- c("core","Ld","pr","R")
  flank <- count_endpoints(alignment_pair(path,30000000L,35000000L))
  x <- as.data.frame(as.list(setNames(as.vector(counts),as.vector(outer(rownames(counts),colnames(counts),
                                                                      paste,sep="_")))))
  x$lw_raw <- flank["raw"]
  x$lw_dup_ns <- 1-flank["ns"]/flank["raw"]
  x$lw_dup_st <- 1-flank["st"]/flank["raw"]
  x$lw_col_ns <- flank["ns"]
  x$lw_col_st <- flank["st"]
  x
}

# Read-one template lengths are a second way to assess genome-wide
# duplication. On the 5 Mb sample only read-one overlap is required.
duplication_sample <- function(row) {
  x <- scan_interval(row$path,"chr14",30000000L,35000000L,c("flag","mapq","isize","pos","mpos"))
  span <- abs(x$isize)
  keep <- which(usable_read(x) & bitwAnd(x$flag,66L)==66L & span>=1L & span<=2000L)
  unique_keys <- unique(data.frame(start=pmin(x$pos[keep],x$mpos[keep])-1L,span=span[keep]))
  data.frame(library=row$library,mark=row$mark,raw=length(keep),collapsed=nrow(unique_keys),
             dup_frac=1-nrow(unique_keys)/length(keep))
}
