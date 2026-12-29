# 29_polycomb/section_29b5_early_sensitivity.R
# How far do the uncertain early antibodies propagate into the summit and flank summaries?
# Unit    a measured local window or a main flanking distance under four assignments
# Inputs  29b2 and b3 measurements, 29b4 heights, 03b grids, 02d labels and 29c04 masks
# Outputs 29_polycomb/tables/identity/ alternate means by local and flank panel and quantitative changes
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29b5_early_sensitivity.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/anchor_regions.R")
source("29_polycomb/landmark_signals.R")
source("29_polycomb/flank_tiles.R")
source("29_polycomb/early_signal_sets.R")
out <- identity_dir
landmarks <- "29_polycomb/tables/landmarks"
rings <- "29_polycomb/tables/rings"
masks <- readRDS("29_coding/tables/masks.rds")
keys <- readRDS(file.path(out,"query_keys.rds"))
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))
window_rows <- split(seq_len(nrow(keys)),keys$panel)
changed_tracks <- unique(changed_ids$track)
print(assignments[exchange!=recorded])
print(changed_ids[,.(track,version,changed_windows,changed_tiles)])

# 29b5.1  Recover every local measurement for the recorded tracks ----
# Compare each recomputed height against 03b BEFORE aggregating. This
# checks the antibody replay and the order of the landmark tables.
window_means <- setNames(lapply(changed_tracks,function(track)
  readRDS(file.path(out,paste0("windows_",track,".rds")))),changed_tracks)
local_profiles <- function(key) {
  indices <- window_rows[[key]]
  id <- keys[indices]
  parts <- strsplit(key,"_",fixed=TRUE)[[1L]]
  panel <- as.data.table(read_panel(parts[1L],parts[2L]))
  selected <- panel[match(id$row,row)]
  stopifnot(all(selected$chrom==id$chrom),all(selected$start==id$start),all(selected$end==id$end))
  heights <- selected[,early_keys,with=FALSE]
  for (track in changed_tracks) {
    fresh <- window_means[[track]][indices,,drop=FALSE]
    stopifnot(all(heights[[track]]==fresh[,"recorded"]))
    for (version in setdiff(colnames(fresh),"recorded"))
      heights[,(paste0(version,"_",track)):=fresh[,version]]
  }
  observed <- readRDS(file.path(landmarks,paste0(key,".rds")))
  stopifnot(identical(observed$row,id$row))
  test <- identity_comparison(heights,observed,key)
  saveRDS(c(list(row=id$row),test$options),file.path(out,paste0("means_",key,".rds")))
  cat(key,length(indices),"windows tested\n")
  test$changes
}
local <- parallel::mclapply(names(window_rows),local_profiles,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(local,is.data.frame,TRUE))
if (length(bad)) stop(names(window_rows)[bad[1]]," ",local[[bad[1]]])
write_precise(rbindlist(local),file.path(out,"local_differences.tsv"))
rm(window_means)
gc()

# 29b5.2  Average tile heights before taking any logarithms ----
# Only three distances in 29b3 store these marks. All received the
# full set of unchanged and newly scaled track heights. Restrict
# maxima or summaries downstream using the stored adequate flag.
main <- ring_boundaries[ring %in% c("k3_5","k6_10","k11_50")]
positions <- rbindlist(lapply(names(panels),function(label)
  readRDS(file.path(landmarks,paste0(label,"_anchor.rds")))[eligible==TRUE,.(landmark,chrom,center)]))
changed_tiles <- setNames(lapply(changed_tracks,function(track)
  readRDS(file.path(out,paste0("tiles_",track,".rds")))),changed_tracks)
flank_profiles <- function(chr) {
  d <- positions[chrom==chr]
  tile <- as.data.table(read_tiles(chr))
  keep <- clear_of_masks(tile,masks) & tile$end-tile$start==1000L
  heights <- tile[,early_keys,with=FALSE]
  for (track in changed_tracks) {
    fresh <- changed_tiles[[track]][[chr]]
    stopifnot(all(heights[[track]]==fresh[,"recorded"]))
    for (version in setdiff(colnames(fresh),"recorded"))
      heights[,(paste0(version,"_",track)):=fresh[,version]]
  }
  values <- cbind(n=1,as.matrix(heights))
  values[!keep,] <- 0
  prefix <- tile_prefix(values)
  colnames(prefix) <- colnames(values)
  differences <- list()
  for (i in seq_len(nrow(main))) {
    bounds <- tile_bounds(d$center,nrow(tile),main$low[i],main$high[i])
    side <- both_sides(prefix,bounds)
    n <- side$total[,1L]
    measurements <- as.data.table(side$total[,-1L]/ifelse(n>0,n,NA_real_))
    name <- paste0(main$ring[i],"_",chr)
    original <- readRDS(file.path(rings,paste0(name,".rds")))
    stopifnot(identical(original$landmark,d$landmark),all(n==original$left_tiles+original$right_tiles))
    test <- identity_comparison(measurements,original[,grep("^e_z(ac|ub)_",names(original)),with=FALSE],name)
    saveRDS(c(list(landmark=d$landmark),test$options),file.path(out,paste0("means_",name,".rds")))
    differences[[name]] <- test$changes
  }
  cat(chr,nrow(d),"landmarks tested in three flanking bins\n")
  rbindlist(differences)
}
flanking <- parallel::mclapply(autos,flank_profiles,mc.cores=workers,mc.preschedule=FALSE)
bad <- which(!vapply(flanking,is.data.frame,TRUE))
if (length(bad)) stop(autos[bad[1]]," ",flanking[[bad[1]]])
write_precise(rbindlist(flanking),file.path(out,"flank_differences.tsv"))

# 29b5.3  Count differences separately by mark, direction and scale ----
differences <- rbind(rbindlist(local),rbindlist(flanking))
report <- differences[grepl("_d$",field),.(n=sum(n),changed=sum(changed),sign_changes=sum(sign_changes),
        largest=max(largest)),by=.(version,field)]
print(report)
write_precise(report,file.path(out,"summary_differences.tsv"))
cat("Saved alternative early mark means and exclusions in",out,"\n")
