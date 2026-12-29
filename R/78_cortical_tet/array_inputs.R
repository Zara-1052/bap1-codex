# 78_cortical_tet/array_inputs.R
# Public GSE271375 beta values are indexed by full probe, not by
# chromosomal coordinate or the leading part of the Illumina ID.
source("shared/measurements.R")
cortex_root <- "78_cortical_tet"
array_tables <- file.path(cortex_root,"tables")
array_input <- function() file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/tet_reference")
array_samples <- function() read.delim(file.path(array_tables,"samples.tsv"))
probe_manifest <- function() readRDS(file.path(array_tables,"manifest.rds"))
# A single physical table carries both inclusion rules. Selection
# precedes estimation so a newly admitted probe can change a rank.
array_probes <- function(version="documented") {
  stopifnot(version %in% c("documented","historical"))
  data <- readRDS(file.path(array_tables,"lab_probes.rds"))
  data[data[[version]],setdiff(names(data),c("historical","documented")),drop=FALSE]
}
array_path <- function(version) file.path(cortex_root,version)
