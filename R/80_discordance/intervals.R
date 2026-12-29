# 80_discordance/intervals.R
# Centered bands are unions of two disjoint half-open intervals.
# For a 500 bp core the left arm has 250 bases below the center
# and the right arm begins at the center and ends 250 bases later.
source("shared/intervals.R")
discord_tables <- "80_discordance/tables"
discord_zones <- list(core=c(0L,250L),edge=c(250L,500L),near=c(500L,1000L),
      mid=c(1000L,2000L),next_band=c(2000L,3000L),outer=c(3000L,12500L),
      far=c(12500L,25000L),region=c(0L,12500L),center1k=c(0L,500L),full=NULL)
names(discord_zones)[5] <- "next"
discord_arms <- function(d,zone) {
  stopifnot(zone %in% names(discord_zones))
  if (zone=="full") return(cbind(a=d$start,b=d$end,c=d$end,d=d$end))
  offsets <- discord_zones[[zone]]
  cbind(a=d$center-offsets[2],b=d$center-offsets[1],
        c=d$center+offsets[1],d=d$center+offsets[2])
}
region_key <- function() readRDS(file.path(discord_tables,"regions.rds"))
autosomes <- paste0("chr",1:19)
mm10_lengths <- function() {
  sizes <- read.delim("04_reference/tables/sequence.tsv")
  setNames(sizes$length[match(autosomes,sizes$chrom)],autosomes)
}
region_exclusions <- function() read.delim(file.path(discord_tables,"mask.tsv.gz"))
