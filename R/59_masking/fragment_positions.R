# 59_masking/fragment_positions.R
# Two kinds of windows. A DNA tile has an even number of bases.
# A peak centered on a single base has an odd-width neighborhood.
source("59_masking/paired_reads.R")
source("20_fragments/fragment_windows.R")
marker_loci <- function() {
  x <- readRDS(file.path(mask_tables,"locus_mask.rds"))
  x[x$source %in% c("frank","ring","ub"), ,drop=FALSE]
}
fragment_counts <- function(sample) readRDS(assay_file(sample$number,sample$index))

# A tile starts in zero-based bin i and spans i, i+1. Its 1 kb
# neighborhood spans four bins, centered at start + 250. Remove
# those four bins before counting the two 1.5 kb flanking arms.
tile_counts <- function(midpoints,n_bins,i) {
  grid <- tabulate(midpoints%/%250L+1L,nbins=n_bins)
  prefix <- c(0L,cumsum(grid))
  n <- function(lo,hi) prefix[i+hi+1L]-prefix[i+lo+1L]
  small <- n(0L,2L)
  near <- n(-1L,3L)
  cbind(central=small,near=near,flank=n(-7L,9L)-near)
}
# Directly count sorted midpoints for the independent landmarks.
# The original reader kept the first high-quality pair at repeated
# endpoints. The tile method keeps the last, which has the same
# location and span. Check that these choices agree position by position.
independent_markers <- function(f,midpoint,masks,centers) {
  accepted <- which(masks$q30)
  keys <- data.table::data.table(left=f$left[accepted],span=f$span[accepted])
  first <- accepted[!duplicated(keys)]
  last <- which(masks$unique)
  stopifnot(identical(midpoint[first],midpoint[last]),identical(f$span[first],f$span[last]))
  indices <- list(proper=seq_len(nrow(f)),q30=accepted,unique=first,
             short=first[f$span[first]<100L],
             nucleosomal=first[f$span[first]>=100L & f$span[first]<180L],
             long=first[f$span[first]>=180L])
  hits <- array(0L,c(length(centers),length(indices),2L),
            dimnames=list(NULL,names(indices),c("center","flank")))
  for (label in names(indices)) {
    m <- sort.int(midpoint[indices[[label]]],method="radix")
    central <- midpoint_count(m,centers-500L,centers+500L)
    full <- midpoint_count(m,centers-2000L,centers+2000L)
    hits[,label,"center"] <- central
    hits[,label,"flank"] <- full-central
    if (label=="unique") {
      j <- which.max(central)
      distance <- abs(m-centers[j])
      stopifnot(sum(distance<=500L)==central[j],
                sum(distance>500L & distance<=2000L)==full[j]-central[j])
    }
  }
  stopifnot(all(hits[,"unique", ]==hits[,"short", ]+hits[,"nucleosomal", ]+hits[,"long", ]))
  list(counts=hits,same=length(first),different_record=sum(first!=last))
}

# Full-width counts from the underlying dyads' aligned fragments.
# Cross-check one high-coverage and two edge windows per chosen
# chromosome without reusing prefix sums or bin boundaries.
count_reference <- function(f,sites,centers,length_bp,check=FALSE) {
  midpoint <- f$left+(f$span-1L)%/%2L
  stopifnot(min(f$left)>=0L,min(f$span)>0L,max(f$left+f$span)<=length_bp,
            all(diff(f$span)[diff(f$left)==0L]>=0))
  include <- midpoint_filters(f)
  depth <- vapply(include,sum,0.0)
  bins <- ceiling(length_bp/250)
  i <- sites%/%250L
  stopifnot(min(i)>=7L,max(i)+9L<=bins,all(sites%%500L==0L))
  frame <- array(0L,c(length(sites),3L,length(mask_rules)),dimnames=list(NULL,mask_bands,mask_rules))
  for (label in mask_rules) frame[,,label] <- tile_counts(midpoint[include[[label]]],bins,i)
  stopifnot(all(frame[,,"unique"]==frame[,,"short"]+frame[,,"nucleosomal"]+frame[,,"long"]))
  marker <- independent_markers(f,midpoint,include,centers)
  control <- NULL
  if (check) {
    peaks <- c(1L,length(i),which.max(frame[,"near","unique"]))
    pos <- midpoint[include$unique]
    control <- do.call(rbind,lapply(peaks,function(k) {
      x <- sites[k]+250L
      n <- vapply(c(250L,500L,2000L),function(h) sum(pos>=x-h & pos<x+h),integer(1))
      n[3] <- n[3]-n[2]
      stopifnot(all(n==frame[k, ,"unique"]))
      data.frame(start=sites[k],central=n[1],near=n[2],flank=n[3])
    }))
  }
  list(frame=frame,markers=marker$counts,depth=depth,checks=control,
       duplicate_rows=marker$different_record)
}
