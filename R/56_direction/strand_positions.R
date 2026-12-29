# 56_direction/strand_positions.R
# Return a coordinate-sorted dictionary for the source reference, with
# one-based R row indices into both the lab grid and earlier collapsed
# counts. An inverted chain reverses the physical strand assignment.
source("56_direction/selected_sites.R")
strand_dictionary <- function(chr,pilot) {
  grid <- read_words(chr)$pos
  if (pilot) {
    earlier <- readRDS(file.path("01_measurements/wgbs",paste0(chr,".rds")))$pos
    i <- match(grid,earlier)
    stopifnot(!anyNA(i))
    return(list(source=grid,order=seq_along(grid),flip=rep(FALSE,length(grid)),size=length(grid),
                prior=i,used=seq_along(grid)))
  }
  earlier <- readRDS(file.path("46_ring_dna/maps",paste0(chr,".rds")))
  exact <- readRDS(file.path("53_sequence/agreement",paste0(chr,".rds")))
  keep <- which(exact)
  i <- match(grid[keep],earlier$mm10)
  pair <- earlier$reciprocal
  j <- match(grid[keep],pair$mm10)
  stopifnot(!anyNA(i),!anyNA(j),!anyDuplicated(pair$mm9))
  source <- pair$mm9[j]
  reversed <- pair$strand[j]=="-"
  k <- order(source)
  stopifnot(all(diff(source[k])>=2))
  list(source=source[k],order=keep[k],flip=reversed[k],size=length(grid),prior=i,used=keep)
}
# For an input position use the most recent reference C if it is
# exactly the same base or the immediately preceding base of the CG.
strand_counts <- function(calls,index) {
  p <- calls$pos-1L
  stopifnot(all(diff(p)>0L))
  j <- findInterval(p,index$source)
  k <- which(j>0L & p-index$source[pmax(j,1L)]<2L)
  row <- j[k]
  negative <- xor(p[k]!=index$source[row],index$flip[row])
  slot <- index$order[row]+index$size*as.integer(negative)
  stopifnot(!anyDuplicated(slot))
  result <- matrix(0L,nrow=index$size*2L,ncol=2L)
  result[slot,1] <- calls$m[k]
  result[slot,2] <- calls$m[k]+calls$u[k]
  dim(result) <- c(index$size,2,2)
  dimnames(result) <- list(NULL,c("plus","minus"),c("m","n"))
  result
}
collapsed_counts <- function(chr,stage,sample,i) {
  if (stage=="pilot") {
    previous <- readRDS(file.path("01_measurements/wgbs",paste0(chr,".rds")))$counts
    x <- previous[i,sample, ]
    return(cbind(x[,"m"],x[,"m"]+x[,"u"]))
  }
  readRDS(file.path("45_acquisition/tab",sample,paste0(chr,".rds")))[i, ,drop=FALSE]
}
