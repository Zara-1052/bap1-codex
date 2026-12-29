# 92_provenance/consensus.R
# Whole-peak support and base-by-base support are different claims about
# overlapping calls. These operations accept zero-based, half-open BEDs.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
genome <- c(mouse_autosomes,"chrX","chrY","chrM")

# Encode BED endpoints for ordered searches over the mouse chromosomes.
# Adjacent chromosomes have at least 50 Mb of separation. The numeric
# key preserves exact integers at this scale and is never exported as bp.
encoded <- function(bed) {
    index <- match(bed$chrom,genome)
    stopifnot(!anyNA(index),all(bed$start>=0L & bed$end>bed$start & bed$end<250000000))
    offset <- (index-1)*250000000
    list(left=offset+bed$start,right=offset+bed$end)
}
bed_calls <- function(path,chromosomes=c(mouse_autosomes,"chrX")) {
    d <- fread(path,header=FALSE,select=1:3,col.names=c("chrom","start","end"))
    d[chrom %in% chromosomes]
}

# Count a query as supported once whenever a library has any peak with
# start < query end and end > query start, including nested intervals.
overlap_calls <- function(query,peaks) {
    x <- encoded(query)
    y <- encoded(peaks)
    started <- findInterval(x$right,sort(y$left,method="radix"),left.open=TRUE)
    ended <- findInterval(x$left,sort(y$right,method="radix"))
    started>ended
}

# Split at all observed edges, including the target consensus. Within
# each piece every library either covers all bases or none. Multiple
# overlapping records from one library still count only once.
peak_partition <- function(libraries,consensus) {
    sets <- c(libraries,list(target=consensus))
    boundaries <- lapply(sets,encoded)
    edges <- sort(unique(unlist(boundaries,use.names=FALSE)),method="radix")
    covered <- vapply(boundaries,function(x) {
        change <- tabulate(match(x$left,edges),nbins=length(edges))-
                  tabulate(match(x$right,edges),nbins=length(edges))
        cumsum(change)>0
    },logical(length(edges)))
    stopifnot(!any(covered[length(edges),]))
    hit <- covered[-length(edges),,drop=FALSE]
    list(left=head(edges,-1L),right=tail(edges,-1L),width=diff(edges),
         target=hit[,"target"],covered=hit[,seq_along(libraries),drop=FALSE])
}

# Join all adjacent selected pieces. Exactly touching calls merge. A gap
# of one base gives a new interval. Return ordinary BED coordinates.
merge_pieces <- function(part,selected) {
    first <- which(selected & !c(FALSE,head(selected,-1L)))
    last <- which(selected & !c(tail(selected,-1L),FALSE))
    origin <- part$left[first]%/%250000000
    data.table(chrom=genome[origin+1L],start=as.integer(part$left[first]-origin*250000000),
               end=as.integer(part$right[last]-origin*250000000))
}

# Compare target intervals with merged, non-overlapping candidates whose
# starts are ordered. Distinct candidate starts differ by at least two
# bases, so at most two can be within one base of a given start.
matches_within_one <- function(target,candidates,tolerance=1L) {
    stopifnot(tolerance %in% c(0L,1L))
    x <- encoded(target)
    y <- encoded(candidates)
    stopifnot(all(diff(y$left)>=2),all(head(y$right,-1L)<tail(y$left,-1L)))
    ix <- findInterval(x$left,y$left)
    close <- function(j) {
        i <- pmax(j,1L)
        j>0 & j<=length(y$left) &
           abs(y$left[i]-x$left)<=tolerance & abs(y$right[i]-x$right)<=tolerance
    }
    close(ix) | close(ix+1L)
}

# A component consists of all overlapping or touching peaks. Take it
# whole if enough different libraries support any part of the component.
component_support <- function(part) {
    union <- rowSums(part$covered)>0L
    starts <- union & !c(FALSE,head(union,-1L))
    id <- cumsum(starts)
    present <- rowsum(part$covered[union,,drop=FALSE]*1L,id[union],reorder=FALSE)>0L
    support <- integer(length(union))
    support[union] <- rowSums(present)[id[union]]
    support
}

# Weight each base once, relative to the union of target and candidate.
base_jaccard <- function(part,selected) {
    shared <- sum(part$width[selected & part$target])
    total <- sum(part$width[selected | part$target])
    shared/total
}
