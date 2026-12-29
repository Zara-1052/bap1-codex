# 56_mixtures/common_positions.R
# Laboratory and public cell-class measurements have different
# missing values. Carry the number of contributing dyads in each
# column before deciding whether to retain a window.
source("56_mixtures/window_inputs.R")
grid_folder <- "56_mixtures/windows"
covered_means <- function(value,row,eligible=is.finite(value)) {
  if (is.null(dim(eligible))) eligible <- matrix(eligible,nrow(value),ncol(value))
  stopifnot(identical(dim(value),dim(eligible)),length(row)==nrow(value),!anyNA(eligible))
  value[!eligible] <- 0
  count <- rowsum(eligible*1L,row,reorder=FALSE)
  total <- rowsum(value,row,reorder=FALSE)
  level <- total/count
  stopifnot(all(is.finite(level)==(count>0)))
  list(level=level,count=count)
}
window_profile <- function(level,count,dyads,minimum=1L,common=FALSE) {
  least <- minimum_count(count)
  eligible <- least>=minimum
  if (common) stopifnot(all(maximum_count(count)==least))
  stopifnot(all(is.finite(level[eligible,,drop=FALSE])))
  list(level=level,eligible=eligible,count=least,dyads=dyads)
}
# Match the observed sites to a separate reference in each class.
# Then restore the mean of all supported reference positions in
# that window. This assumes the observed residual is representative.
center_windows <- function(value,reference,base,row) {
  residual <- value-reference
  centered <- covered_means(residual,row)
  restored <- centered$level+base
  window_profile(restored,centered$count,centered$count[,1])
}
# Require the very same CpGs for every compared class and laboratory
# sample. When windows are later weighted by number of shared dyads,
# the resulting mean gives each retained CpG a single vote.
identical_dyads <- function(values,row) {
  keep <- rowSums(!is.finite(values))==0L
  estimates <- covered_means(values,row,keep)
  result <- window_profile(estimates$level,estimates$count,estimates$count[,1],common=TRUE)
  result$shared <- which(keep)
  result
}
read_mature_grid <- function(half,name) readRDS(file.path(grid_folder,paste0(half,"_",name,".rds")))
