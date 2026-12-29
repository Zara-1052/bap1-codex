# 29_polycomb/section_29b4_antibody_windows.R
# Which early H2A.Zac and H2A.Zub measurements would change after repeating the sample assignment?
# Unit    a 50 bp track height, then its mean inside a local window or 1 kb tile
# Inputs  29b1 landmarks, 02b grids, 02d assignments, 24zc remapped heights and 04 chromosome sizes
# Outputs 29_polycomb/tables/identity/ individual changed tracks for both alternative assignments
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29b4_antibody_windows.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
source("29_polycomb/landmark_signals.R")
source("24_offsets/early_heights.R")
out <- "29_polycomb/tables/identity"
dir.create(out,showWarnings=FALSE,recursive=TRUE)
landmarks <- "29_polycomb/tables/landmarks"
identity <- "24_offsets/tables/identity"
heights <- readRDS(file.path(identity,"height_map.rds"))
changed <- fread(file.path(identity,"repeat_tracks.tsv"))[different>0]
assignment <- fread("02_chromatin_signals/identity/assignments.tsv")
lengths <- fread("04_reference/tables/sequence.tsv",select=c("chrom","length"))
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
print(assignment[exchange!=recorded])
print(changed[,.(version,mark,track,different)])
stopifnot(all(changed$track %in% assignment$track),!anyDuplicated(changed,by=c("version","track")))

# 29b4.1  Use the same intervals for every label hypothesis ----
# A gene's body and its TSS have different boundaries. Peak panels
# use three centered intervals as well as the complete called peak.
panel_windows <- function(assay) {
  locations <- readRDS(file.path(landmarks,paste0(assay,"_anchor.rds")))
  widths <- c(core=200L,near=500L,local=2000L)
  rbindlist(lapply(panels[[assay]],function(label) {
    key <- locations[,.(landmark,row,chrom,start,end,center)]
    if (label=="tss") key[,c("start","end"):=list(center-1000L,center+1000L)]
    if (label %in% names(widths)) {
      r <- widths[[label]]
      key[,c("start","end"):=list(center-r,center+r+1L)]
    }
    key[,panel:=paste0(assay,"_",label)]
    key
  }))
}
queries <- rbindlist(lapply(names(panels),panel_windows))
print(queries[,.(n=.N),by=panel])
saveRDS(queries,file.path(out,"query_keys.rds"))
index <- split(seq_len(nrow(queries)),queries$chrom)

# 29b4.2  Apply p99 rescaling at the original 50 bp resolution ----
# Exclusion can change the normalization of a retained control. Reuse
# a height only when the exhaustive 24zc check found no altered bins.
# The last incomplete tile remains in this output for a direct comparison
# with 03b. Section 29b5 omits it from the flanking averages.
repeat_track <- function(id) {
  versions <- c("recorded",changed[track==id,version])
  local <- matrix(NA_real_,nrow(queries),length(versions),dimnames=list(NULL,versions))
  tiles <- list()
  for (chr in autos) {
    selected <- index[[chr]]
    d <- queries[selected]
    profile <- read_track(chr,id,bins)
    size <- lengths[chrom==chr,length]
    starts <- seq.int(0L,size-1L,by=1000L)
    ends <- pmin(starts+1000L,size)
    cells <- matrix(NA_real_,length(starts),length(versions),dimnames=list(NULL,versions))
    for (version in versions) {
      values <- early_heights(profile,id,version,heights)
      if (version=="recorded") stopifnot(all(values==profile))
      local[selected,version] <- float32(signal_mean(values,d$start,d$end))
      cells[,version] <- float32(signal_mean(values,starts,ends))
    }
    stopifnot(all(is.finite(cells)))
    tiles[[chr]] <- cells
  }
  stopifnot(all(is.finite(local)))
  saveRDS(local,file.path(out,paste0("windows_",id,".rds")))
  saveRDS(tiles,file.path(out,paste0("tiles_",id,".rds")))
  regions <- colSums(local!=local[,"recorded"])
  grid <- Reduce("+",lapply(tiles,function(x) colSums(x!=x[,"recorded"])))
  cat(id,"measured at",nrow(local),"windows\n")
  data.table(track=id,version=versions,total_windows=nrow(local),changed_windows=regions,
             total_tiles=sum(vapply(tiles,nrow,1L)),changed_tiles=grid)
}
ids <- unique(changed$track)
pieces <- parallel::mclapply(ids,repeat_track,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(pieces,is.data.frame,TRUE))
if (length(bad)) stop(ids[bad[1]]," ",pieces[[bad[1]]])
changes <- rbindlist(pieces)
print(changes)
write_precise(changes,file.path(out,"changed_windows.tsv"))
cat("Saved recalibrated local means and tiles under",out,"\n")
