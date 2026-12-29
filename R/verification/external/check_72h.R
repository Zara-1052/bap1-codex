# Rscript verification/external/check_72h.R
# Exact group, x positions, support and one-decimal text. The 2e-11
# point allowance for the spatial estimates also applies to this plot.
source("verification/core/compare.R")
out <- "72_tet_changes/tables"
old <- "../investigations/tet_reference/results"
regions <- read_tsv(file.path(old,"paired.tsv.gz"))
pools <- read_tsv(file.path(old,"paired_libraries.tsv.gz"))
labels <- c("pc_early","pc_late","frank_early","frank_late","frank_early_pc_late","frank_late_pc_early")
names <- c("Early","Late","Early","Late","PC late / Frank early","PC early / Frank late")
locations <- c(0,1,2.55,3.55,5.2,6.4)
regions <- subset(regions,support=="common" & minimum==1L & window=="coreMinusFlank" &
           group %in% labels & key %in% c("pcKO_h","baKO_h"))
regions$x <- locations[match(regions$group,labels)]
regions$label <- names[match(regions$group,labels)]
points <- read_tsv(file.path(out,"spatial_points.tsv"))
labels_of <- function(x) {
  v <- x[order(x$key,x$group), ]
  sprintf("%+.1f",v$estimate)
}
stopifnot(identical(labels_of(regions),labels_of(points)))
checks <- list()
checks$points <- compare_tables(points,regions[names(points)],"labels and points",
        c("key","group"),c("lo","hi","estimate"),2e-11)
data <- subset(pools,stage=="adult" & key=="h" & window=="coreMinusFlank" & group %in% labels)
ref <- do.call(rbind,lapply(8:11,function(i) {
  ctrl <- paste0("lib",i)
  mut <- paste0("lib",i+4)
  data.frame(group=data$group,pair=i-7,control=ctrl,mutant=mut,
       x=locations[match(data$group,labels)]+seq(-.22,-.08,length.out=4L)[i-7],
       observed=data[[mut]]-data[[ctrl]])
}))
checks$pools <- compare_tables(file.path(out,"spatial_pools.tsv"),ref,"individual pools",
          c("pair","group"),"observed",2e-11)
stopifnot(all(inside <- ref$observed>= -4 & ref$observed<=6),
    all(points$lo>=ifelse(points$key=="pcKO_h",-13,-4)),all(points$hi<=ifelse(points$key=="pcKO_h",14,6)))
save_comparison(do.call(rbind,checks),"verification/external/72h.tsv")
