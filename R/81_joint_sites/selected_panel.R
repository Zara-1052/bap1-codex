# 81_joint_sites/selected_panel.R
# Preserve the 80b reference row numbers. These need not be consecutive
# after selection. Every profile is in precisely the same order as panel.
source("81_joint_sites/band_profiles.R")
panel_root <- file.path(joint_root,"selected")
main_bands <- c("core","mid","outer","full","region")
all_bands <- names(discord_zones)
panel_contexts <- c("CAC","other_CA","CC","CTC")
response_classes <- c("U","A","both","neither","upup")
read_panel_map <- function() readRDS(file.path(panel_root,"panel.rds"))
panel_masks <- function() readRDS(file.path(panel_root,"support.rds"))
assigned_weights <- function() readRDS(file.path(panel_root,"weights.rds"))
panel_dna <- function(zone) readRDS(file.path(panel_root,paste0("dna_",zone,".rds")))
panel_marks <- function(zone) readRDS(file.path(panel_root,paste0("chromatin_",zone,".rds")))
screen_calls <- function() readRDS(file.path(discord_tables,"selections.rds"))
transfer_map <- function() read.delim("79_same_sites/regions/assignments.tsv")
# Link each window by its original integer key. The chromosome and
# left boundary must agree independently for every repeated assignment.
link_windows <- function(d,code,windows) {
  ix <- match(d$site,windows$ref)
  bad <- which(is.na(ix) | d$chrom!=windows$chrom[ix] | d$start!=windows$start[ix])
  if (length(bad)) stop(code," mismatched window ",d$site[bad[1]])
  data.frame(row=windows$row[ix],comparison=code,assignment=d$assignment,group=d$group,weight=d$weight)
}
# The five requested profiles need shared support in every one of
# five contexts. The farther profile additionally needs the other bands.
joint_coverage <- function(counts,bands) {
  fields <- paste0("n",c("CG",panel_contexts))
  ok <- lapply(counts[bands],function(z) rowSums(z[fields]>0L)==length(fields))
  Reduce("&",ok)
}
