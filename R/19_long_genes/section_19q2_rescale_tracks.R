# 19_long_genes/section_19q2_rescale_tracks.R
# Does re-estimating the 99th percentile scale after reassignment change long-gene signals?
# Unit    A 50 bp signal bin on a physical early track, then one full 1 kb tile within a gene.
# Inputs  02b native grids, 19b gene-to-tile membership and 24zc track-height translations.
# Outputs 19_long_genes/identity/rescaled/{exchange,exclude}/intervals_unrounded.rds and tile summaries.
# From research/R in mariner_env with BAP1_BINS from 02b run   Rscript 19_long_genes/section_19q2_rescale_tracks.R

source("19_long_genes/regions.R")
source("shared/measurements.R")
source("shared/precision.R")
source("24_offsets/early_heights.R")
base <- "19_long_genes/tables"
out <- "19_long_genes/identity/rescaled"
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
calibration <- read.delim("24_offsets/tables/identity/repeat_tracks.tsv")
height_map <- readRDS("24_offsets/tables/identity/height_map.rds")
membership <- read_long(file.path(base,"gene_tiles.tsv.gz"))
intervals <- readRDS(file.path(base,"intervals_unrounded.rds"))
changed <- subset(calibration,different>0)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
data.table::setDTthreads(1L)
dir.create(out,recursive=TRUE,showWarnings=FALSE)

# 1. Only 50 bp heights that change at the 24zc storage boundary need
# remeasurement. This can include controls. Use the same clean tiles in
# both versions, counting each overlap once per gene as in 19b.
print(changed[c("track","version","different","max_delta")])
stopifnot(!anyDuplicated(membership[c("gid","start")]),all(membership$start%%1000L==0L))
rows <- split(seq_len(nrow(membership)),membership$chrom)
tiles_per_gene <- tabulate(match(membership$gid,intervals$gid),nbins=nrow(intervals))
stopifnot(all(tiles_per_gene*1000L==intervals$valid_bp))
print(head(membership))

# 2. Convert the original 50 bp heights before averaging. The stored
# 1 kb values were single precision, whereas 19b averages those tile
# values in double precision over each gene.
repeat_gene_heights <- function(id) {
  versions <- c("recorded",changed$version[changed$track==id])
  tile_means <- matrix(NA_real_,nrow(membership),length(versions),dimnames=list(NULL,versions))
  for (chr in names(rows)) {
    r <- rows[[chr]]
    starts <- membership$start[r]
    original <- read_track(chr,id,bins)
    for (version in versions) {
      recalibrated <- early_heights(original,id,version,height_map)
      if (version=="recorded") stopifnot(all(original==recalibrated))
      tile_means[r,version] <- float32(signal_mean(recalibrated,starts,starts+1000L))
    }
  }
  stopifnot(all(is.finite(tile_means)))
  means <- rowsum(tile_means,membership$gid,reorder=FALSE)
  genes <- match(rownames(means),intervals$gid)
  means <- means/tiles_per_gene[genes]
  # Test the complete path against the unchanged 19b measurement.
  gap <- abs(means[,"recorded"]-intervals[[id]][genes])
  if (any(gap>0)) stop(id," ",rownames(means)[which.max(gap)]," baseline difference ",max(gap))
  cat(id,nrow(means),"exact recorded gene means. New scales",versions[-1L],"\n")
  list(means=means,rows=genes,summary=data.frame(track=id,version=versions,
    overlaps=nrow(tile_means),tiles_changed=colSums(tile_means!=tile_means[,"recorded"]),
    genes=nrow(means),genes_changed=colSums(means!=means[,"recorded"]),
    largest=apply(abs(means-means[,"recorded"]),2,max),row.names=NULL))
}
ids <- unique(changed$track)
results <- parallel::mclapply(ids,repeat_gene_heights,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(results,is.list,TRUE))
if (length(bad)) stop(ids[bad[1]]," ",results[[bad[1]]])
names(results) <- ids
diagnostics <- do.call(rbind,lapply(results,"[[","summary"))
write_precise(diagnostics,file.path(out,"calibration_changes.tsv"))

# 3. Copy unaffected measurements exactly. Leave DNA fractions and
# coordinates unchanged. Track exclusion occurs in 19e via 02d.
for (policy in c("exchange","exclude")) {
  updated <- intervals
  for (id in changed$track[changed$version==policy]) {
    x <- results[[id]]
    updated[[id]][x$rows] <- x$means[,policy]
  }
  folder <- file.path(out,policy)
  dir.create(folder,showWarnings=FALSE)
  saveRDS(updated,file.path(folder,"intervals_unrounded.rds"))
  cat(policy,"measurements saved in",folder,"\n")
}
