# 65_methylation_panels/chromatin_context.R
# Region labels for the adult audit. The six adult references are
# single sets of called peaks. They cannot resolve a genotype effect.
chip_files <- c(CTCF="CTCF.bed",H3K27ac="beds/H3K27acCerebellumLate2.bed",
  H3K27me3="beds/H3K27me3CerebellumLate1.bed",H3K4me1="beds/H3K4me1CerebellumLate1.bed",
  H3K4me3="beds/H3K4me3CerebellumLate2.bed",Bivalent="beds/Bivalent_Cerebellum_Late.bed")
read_chip <- function(name) {
  x <- data.table::fread(file.path(chip_dir,chip_files[name]),header=FALSE,select=1:3,
                         data.table=FALSE,col.names=c("chr","start","end"))
  x$source_row <- seq_len(nrow(x))
  stopifnot(all(x$start<x$end))
  x
}

# 1. The lab assigned a single label in priority order. An overlap with
# the separately supplied bivalent file applies only after the first
# two tests. A missing TSS is treated as distal. CTCF is descriptive.
state_of <- function(overlap,gap,radius=2000L) {
  near <- is.finite(gap) & gap<=radius
  with(overlap,dplyr::case_when(
    near & H3K4me3 & !H3K27me3 ~ "Active_Promoter",
    near & H3K27me3 & !H3K27ac ~ "Repressed_Promoter",
    Bivalent ~ "Bivalent_Promoter",
    !near & H3K27me3 ~ "Polycomb",
    !near & H3K27ac ~ "Active_Enhancer",
    !near & H3K4me1 & !H3K27ac & !H3K27me3 ~ "Poised_Enhancer",
    TRUE ~ "Unmarked"))
}

# 2. For a second calculation, count starts at or before the final
# query base minus ends before the first base. Pair each query with
# its flanking TSS points. Subtract one because adjacent intervals
# have zero unoccupied bases between them.
ordered_overlaps <- function(query,reference) {
  n <- integer(nrow(query))
  for (chrom in unique(query$chr)) {
    i <- which(query$chr==chrom)
    r <- reference[reference$chr==chrom,]
    n[i] <- findInterval(query$end[i],sort(r$start)) -
            findInterval(query$start[i]-1L,sort(r$end))
  }
  n
}
ordered_distance <- function(query,tss) {
  gaps <- rep(NA_real_,nrow(query))
  inside <- logical(nrow(query))
  for (chrom in unique(query$chr)) {
    i <- which(query$chr==chrom)
    points <- sort(tss$end[tss$chr==chrom])
    if (!length(points)) next
    j <- findInterval(query$start[i]-1L,points)
    left <- c(-Inf,points)[j+1L]
    right <- c(points,Inf)[j+1L]
    inside[i] <- right<=query$end[i]
    gaps[i] <- pmax(0,pmin(query$start[i]-left-1L,right-query$end[i]-1L))
  }
  data.frame(gap=gaps,contains_tss=inside)
}
endpoint_states <- function(query,chip,tss) {
  counts <- as.data.frame(lapply(chip,function(x) ordered_overlaps(query,x)))
  nearest <- ordered_distance(query,tss)
  nearest$chromatin_state <- state_of(as.data.frame(counts>0),nearest$gap)
  list(counts=counts,nearest=nearest)
}
