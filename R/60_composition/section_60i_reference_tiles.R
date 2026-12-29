# 60_composition/section_60i_reference_tiles.R
# Where can the atlas nominate a marker without using the mutant measurements?
# Unit    A nonoverlapping 2.5 kb tile and a preparation half of a cell class
# Inputs  60d grid, 60e reference counts, mm10 masks and 40,41 peak locations
# Outputs 60_composition/tables/{marker_tiles.rds,tile_exclusions.tsv}
# From research/R in mariner_env run   Rscript 60_composition/section_60i_reference_tiles.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/library_grid.R")
source("60_composition/panel_weights.R")
out <- "60_composition/tables"
reference <- load_grid()
size <- 2500L
masks <- c(cre = "/data2/codex/repos/mariner_hi-c/tads/cre_artifact_blacklist.bed",
           artifact = "/data2/codex/repos/mariner_hi-c/abc/reference/mm10_merged_blacklist.bed")
fai <- read.delim(paste0(genome,".fai"),header = FALSE)
lengths <- setNames(fai[[2]],fai[[1]])

# 60i.1  Start with every occupied tile on the lab grid
# first is a zero-based row offset for reconstructing the count sums.
# Require at least ten dyads and exclude every blacklisted overlap.
chromosome <- floor(reference/chromosome_step)
offset <- floor((reference %% chromosome_step)/size)*size
run <- rle(chromosome*chromosome_step+offset)
chr <- as.integer(run$values %/% chromosome_step)
start <- as.integer(run$values %% chromosome_step)
tiles <- data.frame(chrom = autosomes[chr],start,n = run$lengths,end = start+size,
                    first = cumsum(run$lengths)-run$lengths,block = chr*10000L+start%/%100000L)
visible <- tiles$n >= 10 & tiles$end <= lengths[tiles$chrom]
exclusions <- data.frame(decision = "occupied",retained = nrow(tiles))
tiles <- tiles[visible, ]
exclusions <- rbind(exclusions,data.frame(decision = "at_least_10_complete",retained = nrow(tiles)))
for (tag in names(masks)) {
  intervals <- data.table::fread(masks[[tag]],header = FALSE,select = 1:3,col.names = c("chrom","start","end"),
                                nThread = 1,data.table = FALSE)
  tiles <- tiles[!overlaps_bed(tiles,intervals), ]
  exclusions <- rbind(exclusions,data.frame(decision = paste0("after_",tag),retained = nrow(tiles)))
}

# 60i.2  Make a separate universe away from potentially responsive regions
# Include every tested peak in the exclusion, irrespective of genotype
# direction. A summit masks [center−2000, center+2001).
atac <- readRDS("40_spatial/panels/atac_metadata.rds")
ub <- readRDS("40_spatial/panels/ub_metadata.rds")
frank <- readRDS("41_development/tables/frank/anchors.rds")
peaks <- bind_rows(lapply(list(atac,frank,ub),function(d) select(d,chrom,center))) %>%
  transmute(chrom,start = center-2000L,end = center+2001L)
tiles$away <- !overlaps_bed(tiles,peaks)
rownames(tiles) <- NULL
exclusions <- rbind(exclusions,data.frame(decision = "away",retained = sum(tiles$away)))
print(exclusions)
stopifnot(all((reference[tiles$first+1L] %% chromosome_step)%/%size == tiles$start %/% size))
readr::write_tsv(exclusions,file.path(out,"tile_exclusions.tsv"),num_threads = 1)

# 60i.3  Pool the two read channels within every eligible tile
# All positions contribute to the same denominator. The marker scores
# later use the two halves separately, without pooling preparations.
aggregate_tile <- function(reads) {
  total <- c(0,cumsum(as.numeric(reads)))
  as.integer(total[tiles$first+tiles$n+1L]-total[tiles$first+1L])
}
for (half in 0:1) {
  for (name in cell_types) {
    reads <- get_counts(name,half)
    methylated <- aggregate_tile(reads[,"met"])
    depth <- aggregate_tile(reads[,"cov"])
    stopifnot(all(methylated >= 0),all(methylated <= depth))
    tiles[[paste(name,half,"m",sep = "_")]] <- methylated
    tiles[[paste(name,half,"n",sep = "_")]] <- depth
    cat(name,half,"median covered reads per tile",median(depth),"\n")
  }
}
saveRDS(tiles,file.path(out,"marker_tiles.rds"),compress = FALSE)
cat("Saved",nrow(tiles),"tiles with both preparation halves to",out,"\n")
