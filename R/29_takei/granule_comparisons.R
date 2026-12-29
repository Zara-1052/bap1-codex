# 29_takei/granule_comparisons.R
# The same cell labels can enter all three summaries of normal images.
# The two replicates are separate animals. Their labels are not ages.
source("29_takei/image_prediction.R")
summaries <- c(median="",mean="mean__",cell_mean="equal_mean__")
granule_profiles <- function(ids) {
  panels <- list()
  for (r in 1:2) {
    g <- readRDS(file.path(takei_root,paste0("granule_rep",r,".rds")))
    stopifnot(!anyDuplicated(g,by=c("leiden","bin_id")))
    for (cluster in 0:1) {
      panel <- g[leiden==cluster][match(ids,bin_id)]
      stopifnot(identical(panel$bin_id,ids),all(panel$autosome & panel$complete),all(panel$rep==r))
      panels[[paste(r,cluster)]] <- panel
    }
  }
  panels
}
profile_matrix <- function(panel,method) {
  fields <- paste0(summaries[[method]],primary_channels)
  x <- as.matrix(panel[,..fields])
  colnames(x) <- primary_channels
  stopifnot(all(is.finite(x)))
  x
}

# The retained medians have single precision. Preserve that rounding
# in the historical means and denominator before standardizing the
# K36 comparison. Means of spots or cells use double precision.
granule_z <- function(x,method) {
  if (method!="median") return(apply(x,2L,spatial_z))
  np <- reticulate::import("numpy",convert=FALSE)
  float_mean <- function(y)
    array_from_file(np$mean(np$asfortranarray(y,dtype="float32"),axis=0L))
  centered <- float32(sweep(x,2L,float_mean(x),"-"))
  spread <- float32(sqrt(float_mean(float32(centered^2))))
  stopifnot(min(spread)>0)
  float32(sweep(centered,2L,spread,"/"))
}
