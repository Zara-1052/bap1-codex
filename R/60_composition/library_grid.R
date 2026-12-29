# 60_composition/library_grid.R
# Read a single pool on the 18,698,755-position grid of 60d.
# From research/R run   Rscript 60_composition/section_60f_laboratory_dna.R

source("60_composition/atlas.R")
source("shared/measurements.R")
source("shared/age_effects.R")
pool_labels <- c(paste0("ctrl",1:4),paste0("mut",1:4))
laboratory_path <- function(kind,i) {
  file.path("60_composition/lab",paste0(kind,"_",pool_labels[i],".bin"))
}
# The files contain only little-endian binary32 percentages. Retain the
# historical missing rows so the same positions index the public matrices.
read_lab <- function(kind,i) {
  path <- laboratory_path(kind,i)
  readBin(path,what = "numeric",size = 4L,n = file.size(path)/4L,endian = "little")
}
load_grid <- function() {
  x <- readRDS("60_composition/tables/atlas_grid.rds")
  x$reference[!is.na(x$slot)]
}
get_counts <- function(category,half = NULL) {
  one <- function(h) readRDS(file.path("60_composition/counts",paste0(category,"_",h,".rds")))
  if (is.null(half)) one(0L)+one(1L) else one(half)
}
