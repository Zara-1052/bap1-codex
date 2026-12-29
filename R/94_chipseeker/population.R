# 94_chipseeker/population.R
# One row of specifications.tsv names a tested peak set, annotation
# distance and chromosome subset. Preserve the UID for every join.
source("94_chipseeker/annotation_files.R")
source("94_chipseeker/categories.R")
specifications <- read_summary("specifications.tsv")
comparison_fields <- c("gen","label","geometry","tss","chromset")
comparison_id <- function(meta) paste(meta$gen,meta$label,meta$geometry,meta$tss,meta$chromset,sep="/")
stopifnot(!anyDuplicated(comparison_id(specifications)))
population <- function(meta) {
  stopifnot(nrow(meta)==1L)
  d <- readRDS(labeled_path(meta$set,meta$tss))
  keep <- d[[meta$filter]]
  stopifnot(is.logical(keep),!anyNA(keep),sum(keep)==meta$n)
  d[keep,,drop=FALSE]
}
# The original reviewer used a 1.96 normal multiplier. Keep the
# estimate when an omission loses support, leaving its limits missing.
chrom_interval <- function(point,omit) {
  n <- length(omit)
  if (n<2L || any(!is.finite(omit))) return(c(estimate=point,lo=NA_real_,hi=NA_real_))
  se <- sqrt((n-1)/n*sum((omit-mean(omit))^2))
  c(estimate=point,lo=point-1.96*se,hi=point+1.96*se)
}
