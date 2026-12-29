# 29_sides/flank_panels.R
# Keep left and right in genomic coordinates. A gene on the minus
# strand has its transcriptional 5′ end toward the right.
source("29_coding/block_measurements.R")
source("29_regions/regional_measurements.R")
source("29_timing/age_effects.R")
side_root <- "29_sides/tables"
bands <- c("inner","near","outer")
directions <- c("left","right")
k36_ids <- paste0("adult_k36me2_",rep(c("ctrl","mut"),each=6L),"_main_",1:6)
local_fields <- c("ub_c","ub_d","ac_c","ac_d","atac_c","gc","cg")
early_fields <- c("e_ac_c","e_ub_c","e_ac_d","e_ub_d","e_me3_c","P21mP7_input")
side_field <- function(band,name) paste0(band,"_side_",name)
side_key <- function() fread(file.path(side_root,"side_measures.tsv.gz"),
                              select=c("landmark","chrom","center","held"))
side_sites <- function() {
  d <- regional_sites("primary",bands)
  sequence <- fread(file.path(side_root,"composition.tsv.gz"))
  i <- match(sequence$landmark,d$landmark)
  stopifnot(!anyNA(i),!anyDuplicated(i))
  d <- d[i]
  for (band in bands) for (field in c("gc","cg")) {
    l <- sequence[[paste(band,"left",field,sep="_")]]
    r <- sequence[[paste(band,"right",field,sep="_")]]
    d[,(side_field(band,field)):=r-l]
  }
  d
}
side_k36 <- function() readRDS(file.path(side_root,"k36_panels.rds"))
side_plot <- function(d) {
  tracks <- unlist(lapply(age_labels,age_tracks),use.names=FALSE)
  raw <- region_data(d,tracks,bands)
  values <- lapply(raw,function(y)lapply(y,function(x) {
    stopifnot(all(x$valid))
    x$value
  }))
  list(ids=tracks,values=values,pseudo=1)
}
