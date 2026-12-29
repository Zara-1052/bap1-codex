# 29_takei/spatial_inputs.R
# Read original decimal CSVs with the authors' parser. The small changes
# caused by another parser can split ties among the regional medians.
source("shared/formats.R")
source("shared/precision.R")
takei_csv <- function(path) {
  pandas <- reticulate::import("pandas",convert=FALSE)
  data.table::as.data.table(reticulate::py_to_r(pandas$read_csv(path)))
}

# Cell identity belongs to a replicate, a field of view and a cell number.
# The mRNA cluster label alone does not identify an individual nucleus.
identity_fields <- c("rep","fov","cellID")
ensemble <- c("0+1"="Granule","2"="Bergmann","4"="MLI1","6+11"="Purkinje","7"="MLI2+PLI")
clusters <- strsplit(names(ensemble),"+",fixed=TRUE)
cell_types <- setNames(rep(unname(ensemble),lengths(clusters)),unlist(clusters))
position_fields <- c("n_rad_score","n_per_dist(um)")
markers <- c("H3K27me2","H3K27me3","H3K27ac","H3K9me3","H4K20me3","LaminB1",
             "H3K4me3","RNAPIISer5-P","SF3A66","RYBP","mH2A1","H3K4me2",
             "RNAPIISer2-P","MajSat","H3","H3K9me2","H3K36me2","H3K36me3",
             "RING1B","H2AK119u1","EZH2","JARID2","SUZ12","BRD4")
channels <- c(markers,position_fields)
paired_channels <- c("H3K27me2","H3K27me3","H3K27ac","RNAPIISer5-P","SF3A66","H4K20me3")
primary_channels <- c("H3K27me2","H3K27me3","H3K9me3","H4K20me3","LaminB1",
                      "H3K27ac","H3K4me3","RNAPIISer5-P","SF3A66")
distances <- (1:5)/10
region_keys <- c("bin_id","chrom","start","end","autosome","complete")
profile_names <- c("both_replicates","replicate_1","replicate_2")
proportion <- function(numerator,denominator) {
  result <- numerator/denominator
  result[denominator == 0] <- NA_real_
  result
}
sha256 <- function(path) digest::digest(file=path,algo="sha256",serialize=FALSE)

