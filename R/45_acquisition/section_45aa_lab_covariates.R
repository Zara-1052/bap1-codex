# 45_acquisition/section_45aa_lab_covariates.R
# What other chromatin changes accompany a large normal DNA trajectory?
# Unit: one selected 500 bp tile with three measurements per displayed library.
# Inputs: 02a/b 50 bp tracks, 45l union of selected genomic windows.
# Outputs: 45_acquisition/covariates/<track>.rds,
# tables/{covariate_sources.tsv,lab_covariates.rds}
# Working directory: research/R
# Rscript 45_acquisition/section_45aa_lab_covariates.R

suppressPackageStartupMessages(library(dplyr))
source("45_acquisition/tile_bands.R")
tables <- "45_acquisition/tables"
folder <- "45_acquisition/covariates"
bins <- Sys.getenv("BAP1_BINS","02_chromatin_signals/bins")
dir.create(folder,showWarnings=FALSE)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","2"))
data.table::setDTthreads(1L)
positions <- panel_positions()
manifest <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv")
hashes <- read.delim("02_chromatin_signals/tables/track_hashes.tsv")
adult <- c("ub","k36me2","k36me3","z","zub","zac","gst","ac","me3","atac")
young <- c("ub","ac","me3")
tracks <- manifest %>%
  filter((role=="primary" & ((stage=="adult" & mark %in% adult) | (stage=="P12" & mark %in% young))) |
         mark=="k4")
# Default NA decoding in the original roster treated a blank note as
# missing. This field is metadata only. Keep recorded warnings verbatim.
tracks$note[tracks$note==""] <- NA_character_
print(count(tracks,stage,mark,role,condition))
stopifnot(!anyDuplicated(tracks$track))
data.table::fwrite(tracks,file.path(tables,"covariate_sources.tsv"),sep="\t",na="NA")

# 1. Include the available K4 proxy and reference assays explicitly.
# A normal control-only track can inform the starting level but cannot
# identify a genotype effect by itself.
measure_library <- function(name) {
  file <- file.path(bins,paste0(name,".h5"))
  record <- readRDS(file.path(bins,paste0(name,".rds")))
  expected <- hashes$sha256[match(name,hashes$track)]
  stopifnot(identical(record$source,expected),unname(tools::md5sum(file))==unname(record$check))
  values <- matrix(NA_real_,nrow(positions),3L,dimnames=list(NULL,bands))
  for (chr in unique(positions$chrom)) {
    i <- which(positions$chrom==chr)
    signal <- read_track(chr,name,bins)
    values[i, ] <- three_bands(signal,positions$center[i])
  }
  saveRDS(values,file.path(folder,paste0(name,".rds")))
  cat(name,nrow(values),"tiles. Mean signal",colMeans(values),"\n")
  nrow(values)
}
sizes <- parallel::mclapply(tracks$track,measure_library,mc.cores=workers)
bad <- which(!vapply(sizes,is.numeric,TRUE))
if (length(bad)) {print(tracks[bad, ]);stop(sizes[[bad[1]]])}
stopifnot(all(unlist(sizes)==nrow(positions)))

# 2. Compute mean log2(signal + 1) across separate libraries. Use the
# original array log and reduction order, as small changes can move an
# optimizer along correlated predictor directions.
np <- reticulate::import("numpy",convert=FALSE)
read_values <- function(track) readRDS(file.path(folder,paste0(track,".rds")))
lab <- positions
for (key in unique(paste(tracks$stage,tracks$mark,sep="_"))) {
  selected <- tracks[paste(tracks$stage,tracks$mark,sep="_")==key, ]
  observed <- lapply(selected$track,read_values)
  for (band in bands) {
    prefix <- paste0("lab_",key,"_",band,"_")
    for (gt in unique(selected$condition)) {
      matrix <- vapply(observed[selected$condition==gt],function(z) z[,band],numeric(nrow(positions)))
      values <- np$log2(np$asfortranarray(matrix+1))
      lab[[paste0(prefix,gt)]] <- array_from_file(np$mean(values,axis=1L))
    }
    if ("mut" %in% selected$condition)
      lab[[paste0(prefix,"d")]] <- lab[[paste0(prefix,"mut")]]-lab[[paste0(prefix,"ctrl")]]
  }
}
print(head(lab[c("chrom","start","lab_adult_ub_near_ctrl","lab_adult_ub_near_d","lab_P12_k4_near_ctrl")]))
saveRDS(lab,file.path(tables,"lab_covariates.rds"))
cat("Saved",nrow(tracks),"assays and",ncol(lab)-4,"summaries in",tables,"\n")
