# 56_gabel/mm9_calls.R
# The first series has one row per measured cytosine. The normal
# tissue summaries allow a position to occur up to four times.
source("56_gabel/gabel_samples.R")
gabel_map <- function(chr) {
  mm9 <- readRDS(file.path("46_ring_dna/maps",paste0(chr,".rds")))$mm9
  shared <- strand_dictionary(chr,pilot=FALSE)
  stopifnot(all(diff(mm9)>0L),all(shared$source %in% mm9),
           min(shared$order)>=1L,max(shared$order)<=shared$size)
  list(reference=mm9,source=shared$source,slot=shared$order,flip=shared$flip,size=shared$size)
}
read_gabel_rows <- function(lines) {
  x <- data.table::fread(text=paste(lines,collapse="\n"),header=FALSE,sep="\t",nThread=1L,
          col.names=c("chrom","base","p","di","context","beta","m","n"),data.table=FALSE)
  ok <- x$di=="CG" & x$context=="CG" & x$base %in% c("C","G") &
     x$m>=0 & x$n>=1 & x$n<65536L & x$m<=x$n & abs(x$beta-x$m/x$n)<=1e-9
  bad <- which(is.na(ok) | !ok)
  if (length(bad)) {print(x[bad[1],]);stop("Inconsistent CG row")}
  x
}
# Subtract one for the one-based source and a second base if the
# reported strand is G. The reciprocal lift can switch the side.
place_calls <- function(x,map) {
  reverse <- x$base=="G"
  position <- x$p-1L-as.integer(reverse)
  valid <- findInterval(position,map$reference)
  bad <- which(valid==0L | map$reference[pmax(1L,valid)]!=position)
  if (length(bad)) {print(x[bad[1],]);stop("Not a reference mm9 CG")}
  source <- findInterval(position,map$source)
  observed <- which(source>0L & map$source[pmax(1L,source)]==position)
  i <- source[observed]
  flipped <- map$flip[i]
  minus <- xor(reverse[observed],flipped)
  destination <- map$slot[i]+map$size*as.integer(minus)
  list(row=observed,index=destination,reversed=sum(flipped))
}
# Store three integer fields at each strand. Rows in adjacent input
# chunks may refer to the same cytosine, so add to the existing values.
add_calls <- function(counts,x,placed,pooled) {
  i <- placed$row
  slot <- placed$index
  if (!length(i)) return(counts)
  if (!pooled && (anyDuplicated(slot) || any(counts[slot,"n"]!=0L)))
    stop("Repeated observation in a single-library release")
  contribution <- cbind(m=x$m[i],n=x$n[i],rows=1L)
  if (pooled) {
    contribution <- rowsum(contribution,slot,reorder=FALSE)
    slot <- as.integer(rownames(contribution))
  }
  counts[slot,] <- counts[slot,,drop=FALSE]+contribution
  counts
}
