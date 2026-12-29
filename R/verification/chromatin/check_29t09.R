# All profile values and field IDs are checked individually. The original
# text formatter used the shortest decimal round-tripping to float32 for
# the per-cell protein medians, so compare after that exact conversion.
# The low order of means can vary with reduction order. Missing values and
# all counts are exact, means have an absolute bound of 1e-12.
library(data.table)
source("29_takei/spatial_inputs.R")
source("verification/chromatin/compare_tables.R")
out <- "29_takei/tables"
study <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained/polycomb/takei")
ref <- "../investigations/polycomb/results"
archive <- function(name) file.path(ref,paste0("takei_",name))
old_table <- function(name) fread(archive(name),check.names=FALSE,na.strings=c("","NA"),integer64="double")
old_parquet <- function(name) read_parquet(file.path(study,paste0(name,".parquet")))
new_rds <- function(name) readRDS(file.path(out,paste0(name,".rds")))
new_table <- function(name) fread(file.path(out,name),check.names=FALSE,na.strings=c("","NA"),integer64="double")
region_key <- c("cell_type","bin_id")

source("shared/measurements.R")
for (r in 1:2) {
  key <- paste0("granule_rep",r)
  summary <- paste0(key,"_summary.tsv")
  original <- old_table(summary)
  computed <- new_table(summary)
  stopifnot(original$sha==sha256(original$path),computed$sha==sha256(computed$path))
  compare_tables(paste0("29t_",key,"_size"),computed[,2:6],original[,2:6],"rep")
  cells <- paste0(key,"_cells.tsv.gz")
  x <- new_table(cells)
  y <- old_table(cells)
  for (mark in paste0("median__",primary_channels)) {
    x[,(mark):=float32(get(mark))]
    y[,(mark):=float32(get(mark))]
  }
  compare_tables(paste0("29t_",key,"_cells"),x,y,identity_fields,
                 c("nuc_volume(um3)","total_signal"),atol=1e-12)
  panel <- new_rds(key)
  compare_tables(paste0("29t_",key),panel,old_parquet(key),c("rep","leiden","bin_id"),
                 grep("^(equal_cell__|mean__|equal_mean__)",names(panel),value=TRUE),atol=1e-12)
}

