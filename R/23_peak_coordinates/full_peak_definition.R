# 23_peak_coordinates/full_peak_definition.R
# Only adult DiffBind full peaks with a verified one-based workbook
# start change here. Other input BEDs retain their supplied coordinates.
# Keep the original chapter products in place. Select the reanalysis by
# setting BAP1_PEAK_START=workbook before running an affected section.
peak_start_version <- Sys.getenv("BAP1_PEAK_START","as_read")
stopifnot(peak_start_version %in% c("as_read","workbook"))
workbook_start <- peak_start_version=="workbook"
overlay_root <- if (workbook_start) "92_provenance/tables/overlay" else "22_ubiquitin/tables"
full_peak_bed <- function(path) {
  if (!grepl("(K119ub|K27ac|K27me3)_fullpeak_(up|down|invariant)[.]bed$",basename(path)))
    stop("Unrecognized full-peak source ",path)
  x <- read_bed(path)
  if (workbook_start) x[,start:=start-1L]
  stopifnot(all(x$start>=0L & x$end>x$start))
  x
}
peak_result_dir <- function(study,type="tables") {
  if (workbook_start) file.path("23_peak_coordinates",type,study) else file.path(study,type)
}
