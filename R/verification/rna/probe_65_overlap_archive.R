# Inspect expression names and serialization structure before extracting any saved data.
suppressPackageStartupMessages({library(regioneR);library(regioneReloaded)})
root <- "/data2/rs_256/workdir/overlap/runs"
for (d in c("260623_K27ac_me3_K119ub_K4me3_ATAC","260924_Milo_H2AK119ub_crosswise","260928_Milo_H2AK119ub_crosswise")) {
  x <- readRDS(list.files(file.path(root,d),pattern="_permtest[.]rds$",full.names=TRUE))
  a <- x@parameters$Alist
  print(c(d,length(a)))
  print(head(a,4));print(tail(a,6))
  obj <- parse(text=a,keep.source=FALSE)
  print(all.names(obj,unique=TRUE))
  print(head(names(x@multiOverlaps)))
  print(head(x@multiOverlaps[[1]],3))
  print(length(obj))
}
ns <- asNamespace("regioneReloaded")
for (n in ls(ns)) {
  object <- get(n,ns)
  if (is.function(object)) {
    lines <- grep("norm.zscore|p.adjust|z_score|sd_perm|mean_perm|adj.p_value",deparse(object),value=TRUE)
    if (length(lines)) {cat(n,"\n");cat(lines,sep="\n")}
  }
}
