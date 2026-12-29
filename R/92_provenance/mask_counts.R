# 92_provenance/mask_counts.R
# Assign chromosome-specific fragment midpoints to the class, distance,
# PC1 and mask arrays. Every label is assigned before aggregating by date.
source("91_alignment/paired_reads.R")
source("22_ubiquitin/bin_annotations.R")
source("22_ubiquitin/compartment_effects.R")

# Return the ordinal of the last mask interval intersecting each bin.
# The union controls removal. For overlapping intervals this also reproduces
# the historical last-row attribution in the individual-region table.
mask_owner <- function(n,intervals) {
    owner <- integer(n)
    for (i in seq_len(nrow(intervals))) {
        first <- intervals$start[i]%/%50L+1L
        last <- min(n,(intervals$end[i]-1L)%/%50L+1L)
        if (first<=last) owner[first:last] <- intervals$ordinal[i]
    }
    owner
}

# Match the original 8 classes, 6 quintile labels (-1 for no score)
# and 6 distance strata, separately for each mask and PC1 age.
cell_id <- function(cls,q,d) (cls*6L+q+1L)*6L+d
cell_table <- function(n) {
    value <- which(n>0L)-1L
    data.table(cls=class_names[value%/%36L+1L],pcq=(value%/%6L)%%6L-1L,
               dist=distance_names[value%%6L+1L],n=n[value+1L])
}
cell_count <- function(ann,b,remove_unclean=FALSE,age="adult") {
    q <- ann[[age]][b]
    if (remove_unclean) q[!ann$clean[b]] <- -1L
    tabulate(cell_id(ann$cls[b],q,ann$dist[b])+1L,nbins=288L)
}
# For a Cre deletion sensitivity retain masked and unmasked counts in
# separate strata before recomputing either denominator or territory.
cre_count <- function(ann,b) {
    cell <- cell_id(ann$cls[b],ann$adult[b],ann$dist[b])
    tabulate(1L+cell+288L*(ann$cre[b]>0L),nbins=576L)
}
cre_table <- function(n) {
    rbindlist(list(cell_table(n[1:288])[,cre:=0L],cell_table(n[289:576])[,cre:=1L]))
}
# For the whole-class comparison, preserve the overlay separately,
# including the unreadable observations present in the original files.
footprint <- function(ann,b,owner,n) {
    k <- owner[b]
    L <- ann$cls[b]
    overlay <- ann$overlay[b]
    before <- c(tabulate(L+1L,nbins=8L),tabulate(overlay,nbins=3L))
    excluded <- k>0L
    L2 <- L
    L2[excluded] <- 7L
    after <- c(tabulate(L2+1L,nbins=8L),tabulate(overlay[!excluded],nbins=3L))
    res <- matrix(tabulate((k[excluded]-1L)*8L+L[excluded]+1L,nbins=n*8L),ncol=8,byrow=TRUE)
    colnames(res) <- class_names
    list(before=before,after=after,regions=res)
}
combine_footprints <- function(x) {
    fields <- c(class_names,paste0("ov_",overlay_names[2:4]))
    sums <- function(key) Reduce("+",lapply(x,"[[",key))
    cells <- c(setNames(sums("before"),paste0("orig_",fields)),
               setNames(sums("after"),paste0("nocre_",fields)))
    list(cells=cells,regions=sums("regions"))
}
