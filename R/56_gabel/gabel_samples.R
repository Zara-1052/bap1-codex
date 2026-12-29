# 56_gabel/gabel_samples.R
# Read downloaded SOFT and workbook records in place. No network
# access is needed. The six CG files have two different row conventions.
source("shared/geo_records.R")
source("shared/precision.R")
source("56_direction/strand_positions.R")
gabel_directory <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"downloads/direction")
gabel_tables <- "56_gabel/tables"
gabel_grids <- "56_gabel/strands"
gabel_labels <- c("flox1","flox2","deletion1","deletion2","WT_cerebellum","WT_cortex")
gabel_ids <- paste0("GSM",c(1643930:1643933,1464464:1464465))
gabel_calls <- function(gsm) readRDS(file.path(gabel_grids,paste0(gsm,".rds")))
gabel_filename <- function(series) paste0(series,"_family.soft.gz")
gabel_series <- function(series) {
  paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/",sub("...$","nnn",series),"/",series,
         "/soft/",gabel_filename(series))
}
