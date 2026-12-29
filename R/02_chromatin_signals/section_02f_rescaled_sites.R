# 02_chromatin_signals/section_02f_rescaled_sites.R
# Does repeating library scaling after the identity change alter local site measurements?
# Unit: a 50 bp track height, then a base-weighted window around a reference site.
# Inputs: 02b signal grids, 24zc height remapping, 41e and 42b reference coordinates.
# Outputs: 02_chromatin_signals/identity/rescaled/{track}.rds and windows.rds.
# Working directory: research/R
# Rscript 02_chromatin_signals/section_02f_rescaled_sites.R

source("shared/external_measurements.R")
source("24_offsets/early_heights.R")
source("shared/precision.R")
out <- "02_chromatin_signals/identity/rescaled"
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
height_map <- readRDS("24_offsets/tables/identity/height_map.rds")
changes <- read.delim("24_offsets/tables/identity/repeat_tracks.tsv")
changed <- changes[changes$different>0, ]
radii <- c(core=200L,near=500L,local=2000L,regional=10000L)
roots <- c(frank="41_development/tables/frank",zic="41_development/tables/zic",lineage="42_lineage/tables")
data.table::setDTthreads(1L)

# 1. A changed calibration can affect control tracks too. Reuse the
# original mean only for tracks with no changed 50 bp heights in 24zc.
print(changed[c("version","track","different","max_delta")])
ids <- unique(changed$track)
windows <- dplyr::bind_rows(lapply(roots,function(root) {
  anchors <- readRDS(file.path(root,"anchors.rds"))
  external_windows(anchors,radii)
}),.id="panel")
saveRDS(windows,file.path(out,"windows.rds"))
print(table(windows$panel,windows$window))

# 2. Apply the new scale and rounding before summing over each request.
# Recompute the original value too, so both orders are independently
# checked against the measurements used to fit 41g and 42e.
by_chr <- split(seq_len(nrow(windows)),windows$chrom)
repeat_measurement <- function(id) {
  versions <- c("recorded",changed$version[changed$track==id])
  result <- matrix(NA_real_,nrow(windows),length(versions),dimnames=list(NULL,versions))
  for (chr in names(by_chr)) {
    i <- by_chr[[chr]]
    original <- read_track(chr,id,bins)
    for (version in versions) {
      y <- early_heights(original,id,version,height_map)
      if (version=="recorded") stopifnot(all(y==original))
      result[i,version] <- float32(signal_mean(y,windows$start[i],windows$end[i]))
    }
  }
  stopifnot(all(is.finite(result)))
  path <- file.path(out,paste0(id,".rds"))
  saveRDS(result,path)
  cat(id,nrow(result),"windows saved in",path,"\n")
  data.frame(track=id,version=versions,windows=nrow(result),changed=colSums(result!=result[,"recorded"]),
             maximum=apply(abs(result-result[,"recorded"]),2,max),row.names=NULL)
}
parts <- parallel::mclapply(ids,repeat_measurement,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(parts,is.data.frame,TRUE))
if (length(bad)) stop(ids[bad[1]]," ",parts[[bad[1]]])
report <- dplyr::bind_rows(parts)
print(report)
write_precise(report,file.path(out,"window_changes.tsv"))
cat("Saved alternative input measurements in",out,"\n")
