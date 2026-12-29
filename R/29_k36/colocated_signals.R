# 29_k36/colocated_signals.R
# Compare measurements at identical coordinates. The original adult
# H3K36me2 analysis omits pair 4. The full analysis retains it.
source("29_polycomb/landmark_signals.R")
source("29_polycomb/anchor_regions.R")
joint_marks <- c("k36me2","k36me3","me3","ac","ub","atac")
same_tracks <- function(mark,group,all=FALSE) {
  if (mark=="k36me2" && all) return(paste0("adult_k36me2_",group,"_main_",1:6))
  track_key("adult",mark,group)
}
site_fields <- unlist(lapply(joint_marks,function(mark) {
  c(same_tracks(mark,"ctrl",TRUE),same_tracks(mark,"mut",TRUE))
}),use.names=FALSE)
# Rank within each library across the supplied rows using average
# ranks for ties. Compare both the log of the mean and the mean
# of individual log heights. Both log changes are mutant minus control.
same_interval <- function(x) {
  estimates <- list()
  np <- reticulate::import("numpy",convert=FALSE)
  for (mark in joint_marks) {
    choices <- if (mark=="k36me2") c(TRUE,FALSE) else FALSE
    for (all in choices) {
      a <- same_tracks(mark,"ctrl",all)
      b <- same_tracks(mark,"mut",all)
      before <- as.matrix(x[,a,with=FALSE])
      after <- as.matrix(x[,b,with=FALSE])
      stopifnot(ncol(before)==ncol(after),all(is.finite(before)),all(is.finite(after)))
      key <- if (all) paste0(mark,"_all") else mark
      estimates[[paste0(key,"_d")]] <- ordered_mean(signal_log(after))-ordered_mean(signal_log(before))
      ratio <- (ordered_mean(after)+.1)/(ordered_mean(before)+.1)
      estimates[[paste0(key,"_ratio")]] <- array_from_file(np$log2(np$array(ratio)))
      ranks <- function(x) rowMeans(apply(x,2L,rank,ties.method="average"))/nrow(x)
      estimates[[paste0(key,"_rank")]] <- ranks(after)-ranks(before)
    }
  }
  as.data.table(estimates)
}
