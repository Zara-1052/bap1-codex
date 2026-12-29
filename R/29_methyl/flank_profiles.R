# 29_methyl/flank_profiles.R
# Individual 1 kb tiles are pooled over valid positions.
# The five-pair and six-pair K36 summaries share the same tracks.
source("29_regions/regional_measurements.R")
source("27_esc/window_features.R")
flank_marks <- list(adult=c("me3","k36me2","k36me3","ac","ub","atac","ring"),
                    P12=c("me3","ac","ub"))
panels <- list()
for (age in names(flank_marks)) for (mark in flank_marks[[age]]) {
  label <- if (age=="adult") mark else paste0("e_",mark)
  panels[[label]] <- lab_columns(age,mark)
}
panels$k36me2_six <- paste0("adult_k36me2_",rep(c("ctrl","mut"),each=6L),"_main_",1:6)
flank_columns <- unique(unlist(panels,use.names=FALSE))
pc_labels <- paste0(rep(c("ctrl","mut"),each=3L),"_M",1:3)
stopifnot(all(lab_tracks %in% flank_columns),length(flank_columns)==96L)
# Partial support leaves a mean over the valid observations.
# A tile can enter multiple overlapping summits. Divide by
# the count for each separate group, preserving empty means.
valid_average <- function(x,mask,group) {
  available <- rowsum(1L*mask,group,reorder=FALSE)[,1L]
  x[!mask,] <- 0
  values <- rowsum(x,group,reorder=FALSE)/ifelse(available>0L,available,NA_real_)
  list(n=available,value=values)
}
