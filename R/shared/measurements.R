# shared/measurements.R
# Input cells, region means and file encodings from chapters 01–03.
source("shared/formats.R")
source("shared/intervals.R")

# A float32 stored as an R double has exactly the value the original
# file would contain. Use only at the documented storage boundaries.
float32 <- function(x) {
  z <- readBin(writeBin(as.numeric(x), raw(), size = 4L), what = "numeric", size = 4L, n = length(x))
  if (!is.null(dim(x))) {
    dim(z) <- dim(x)
    dimnames(z) <- dimnames(x)
  }
  z
}
read_sites <- function(chrom) readRDS(file.path("01_measurements/sites", paste0(chrom, ".rds")))
read_counts <- function(stage, chrom) {
  readRDS(file.path("01_measurements/counts", stage, paste0(chrom, ".rds")))
}
read_panel <- function(name, window = "body") {
  readRDS(file.path("03_regions/panels", paste0(name, "_", window, ".rds")))
}
read_tiles <- function(chrom) readRDS(file.path("03_regions/tiles", paste0(chrom, ".rds")))
read_track <- function(chrom, track, bins = Sys.getenv("BAP1_BINS", "02_chromatin_signals/bins")) {
  read_h5(file.path(bins, paste0(track, ".h5")), chrom)
}

# One chromosome per call. Use the identical positions in all libraries.
# The BigWig release is in thousandths. Both the input fractions and the
# returned means were stored at single precision in the original panels.
common_cpg_means <- function(site, start, end) {
  all <- site_bounds(site$pos, start, end)
  common <- site_bounds(site$pos[site$common], start, end)
  ids <- dimnames(site$milli)[[2]]
  fractions <- list()
  for (id in ids) {
    for (mark in c("mc", "hmc")) {
      x <- float32(site$milli[site$common, id, mark] / 1000)
      fractions[[paste0(id, "_", mark)]] <- float32(site_mean(x, common))
    }
  }
  data.frame(nref = all$n, ncg = common$n, fractions, check.names = FALSE)
}

# Exact base-weighted means across all requested tracks. Each element of
# 'tracks' names a library, not a group average. Partial bins count once
# per covered base in the request.
chromatin_means <- function(chrom, start, end, tracks, bins) {
  signals <- lapply(tracks, function(id) {
    values <- read_track(chrom, id, bins)
    float32(signal_mean(values, start, end))
  })
  as.data.frame(setNames(signals, tracks), check.names = FALSE)
}
