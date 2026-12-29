# 42_lineage/section_42d_lab_measurements.R
# What chromatin and CpG signal surrounds each atlas element in lab tissue?
# Unit: one atlas center and window in one library.
# Inputs: 42b autosomal sites, 01b CpGs and 02a–b catalog and grid.
# Outputs: 42_lineage/tables/{core,near,local,regional}.rds.
# Working directory: research/R
# Rscript 42_lineage/section_42d_lab_measurements.R

source("shared/external_measurements.R")
tables <- "42_lineage/tables"
bins <- Sys.getenv("BAP1_BINS", "02_chromatin_signals/bins")
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))
catalog <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv")
missing_tracks <- catalog$track[!file.exists(file.path(bins, paste0(catalog$track, ".h5")))]
if (length(missing_tracks)) stop("Missing 02b grid for ", missing_tracks[1], " in ", bins)
radii <- c(core = 200L, near = 500L, local = 2000L, regional = 10000L)
data.table::setDTthreads(1L)

# 1. The marker definition uses 501 bp elements. Measure a 401 bp central
# region within each one. The larger windows let us remove local background.
sites <- readRDS(file.path(tables, "anchors.rds"))
requests <- external_windows(sites, radii)
p14 <- which(sites$primary & sites$ref_type == "GC_mature_P14")[1]
print(sites[p14, c("peak","ref_type","start","end","center","tss_distance")])
print(requests[requests$index_anchor == p14 - 1L, ])

# 2. Use the same CpGs per pool and partial-bin weighting as in 03b.
# Keep rows outside the primary analysis for the separate sensitivities.
measured <- measure_external(requests, catalog$track, bins, workers)
print(measured[measured$index_anchor == p14 - 1L, 1:9])
save_windows(measured, tables)
