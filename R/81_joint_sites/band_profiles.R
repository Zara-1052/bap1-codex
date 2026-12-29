# 81_joint_sites/band_profiles.R
# Join the two cytosine measurements without transferring site-level
# weights or genotypes. 'row' identifies the interval. 'zone' selects
# its two boundary pairs. Neither one alone identifies a measurement.
source("81_joint_sites/site_geometry.R")
read_joint_chromosome <- function(chr) {
  cg <- readRDS(file.path(joint_root,"cg",paste0(chr,".rds")))
  ch <- readRDS(file.path(joint_root,"noncg",paste0(chr,".rds")))
  stopifnot(identical(cg$row,ch$row),identical(cg$zone,ch$zone),!anyDuplicated(cg[c("row","zone")]))
  data.frame(cg[setdiff(names(cg),"zone")],ch[setdiff(names(ch),"row")],check.names=FALSE)
}
