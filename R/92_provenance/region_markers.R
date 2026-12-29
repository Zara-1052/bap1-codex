# 92_provenance/region_markers.R
# The archived marker and local reference intervals are mm10 [start,end).
# The focal 1.5 kb footprint was suggested by the plotted data.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
source("shared/precision.R")
source("shared/formats.R")
sites <- data.table(region=c("footprint","near_left","near_right","deleted","left","right"),
       chrom=rep(c("chr6","chr14"),each=3L),
       start=c(64733500L,63733500L,64745000L,31254032L,31251449L,31257288L),
       end=c(64735000L,64715000L,65735000L,31256791L,31253575L,31259944L))
sites[,bp:=end-start]
narrow_ratio <- function(footprint,near) {
    (footprint/sites[region=="footprint",bp])/(near/sites[startsWith(region,"near_"),sum(bp)])
}
deletion_ratio <- function(target,flank) {
    (target/sites[region=="deleted",bp])/(flank/sites[region %in% c("left","right"),sum(bp)])
}
