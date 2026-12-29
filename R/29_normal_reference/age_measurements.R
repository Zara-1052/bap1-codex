# 29_normal_reference/age_measurements.R
# Return a coordinate-matched list of counts and densities for a
# selected region type. Population-specific transformations use
# the data left after selecting that population.
source("29_visibility/within_levels.R")
normal_root <- "29_normal_reference/tables"
assays <- c("normal","me1","early","adult")
normal_groups <- c("all","expressed","short","long","all_long","interior","sites")
normal_scales <- c("density","half","rank")
normal_order <- c("ordered","exchanged")
chromosome_order <- paste0("chr",1:19)
normal_counts <- function(which) {
  units <- switch(which,interior="blocks",sites="sites","genes")
  readRDS(file.path(normal_root,paste0(units,"_measurements.rds")))
}
use_regions <- function(d,group) {
  if (group=="sites") return(rep(TRUE,nrow(d)))
  if (group=="interior") {
    n <- d[,.(n=sum(internal)),by=id]
    eligible <- d$expressed & d$internal & n$n[match(d$id,n$id)]>=2L
    return(eligible)
  }
  long <- d$gene_bp>=100000L
  switch(group,all=d$eligible,expressed=d$expressed,short=d$expressed & !long,
         long=d$expressed & long,all_long=long)
}

# Return one matrix per assay. In a block comparison, rank
# all retained blocks before subtracting the mean of each gene.
scale_levels <- function(d,group,scale,n,rate,meta) {
  if (scale=="density") {
    offset <- if (group=="sites") .25 else .025
    y <- historical_log(rate+offset)
  } else if (scale=="rank") {
    y <- (apply(rate,2L,rank,ties.method="average")-.5)/nrow(rate)
  } else {
    stopifnot(scale=="half")
    if (group=="sites") adjusted <- (n+.5)*1e6 else {
      width <- if (group=="interior") d$bp else d$retained_bp
      adjusted <- (n+.5)*1e9/width
    }
    y <- historical_log(sweep(adjusted,2L,meta$map30,"/"))
  }
  if (group=="interior") y <- within_gene(y,d$id)
  stopifnot(all(is.finite(y)))
  y
}
age_panel <- function(raw,group,scale) {
  keep <- use_regions(raw$d,group)
  d <- raw$d[keep]
  w <- rep(1,nrow(d))
  if (group=="interior") {
    w <- 1/d[, .N,by=id][d,on="id",N]
    stopifnot(nrow(d)==11509L,uniqueN(d$id)==1451L)
  }
  stopifnot(setequal(d$chrom,chromosome_order))
  x <- list()
  for (label in assays)
    x[[label]] <- scale_levels(d,group,scale,raw$count[[label]][keep,,drop=FALSE],
             raw$rate[[label]][keep,,drop=FALSE],raw$meta[[label]])
  list(d=d,w=w/sum(w),x=x,meta=raw$meta)
}
