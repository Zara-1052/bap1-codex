# 41_development/section_41f_lab_measurements.R
# Which lab measurements can we make at each external position?
# Unit: one external site, window and lab library.
# Inputs: 41e positions, 01b CpGs, 02a tracks and 02b 50 bp signal.
# Output: 41_development/tables/{frank,zic}/*.rds, one table per geometry.
# Working directory: research/R
# Rscript 41_development/section_41f_lab_measurements.R

source("shared/external_measurements.R")
tables <- "41_development/tables"
bins <- Sys.getenv("BAP1_BINS", "02_chromatin_signals/bins")
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "3"))
catalog <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv")
radii <- c(core = 200L, near = 500L, local = 2000L, regional = 10000L)
data.table::setDTthreads(1L)

# 1. One early H3K27ac example. A site may fall inside several windows.
# Only the CpGs shared by all 16 pools enter their mean fractions.
frank <- readRDS(file.path(tables, "frank/anchors.rds"))
dhs <- external_windows(frank, radii)
example <- which(frank$clean & frank$distal & frank$ac_class == "Early")[1]
region <- dhs[example, ]
sites <- read_sites(region$chrom)
inside <- sites$pos >= region$start & sites$pos < region$end
print(region)
print(data.frame(pos = sites$pos[inside], shared = sites$common[inside]))
print(common_cpg_means(sites, region$start, region$end)[1:6])
print(chromatin_means(region$chrom, region$start, region$end, catalog$track[1:3], bins))

# 2. Keep the full Zic interval separately. In both panels each library
# contributes the mean signal over bases including the partial edge bins.
zic <- readRDS(file.path(tables, "zic/anchors.rds"))
zic_windows <- external_windows(zic, c(full = NA_integer_, radii))
dhs_measured <- measure_external(dhs, catalog$track, bins, workers)
save_windows(dhs_measured, file.path(tables,"frank"))
zic_measured <- measure_external(zic_windows, catalog$track, bins, workers)
save_windows(zic_measured, file.path(tables,"zic"))
