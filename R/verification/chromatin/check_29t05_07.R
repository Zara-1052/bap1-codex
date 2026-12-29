# Verify all count and membership decisions exactly. Rank correlations
# and binary64 arithmetic are bounded by 1e-12 absolute error. The original
# Pearson reduction of float32 columns kept single precision. Allow eight
# single-precision units at correlation 1 for centering, normalization,
# reduction and rounding. R uses doubles and zero crossings are checked.
# Assigned-spot cell fractions use binary64 reciprocal weights summed per
# field and then across fields, with 1e-12 headroom for reduction order.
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

for (label in c("reconstruction_median","reconstruction_edge","reconstruction_counts",
               "fraction_denominators","fraction_rules","assigned_markers","assigned_edges")) {
  key <- switch(label,reconstruction_median=c("cell","marker"),reconstruction_edge=c("cell","distance"),
             reconstruction_counts="cell",fraction_denominators=c("cell","source"),
             fraction_rules=c("cell_type","test"),assigned_markers=c("cell","marker"),
             assigned_edges=c("cell","threshold"))
  numeric <- switch(label,reconstruction_median=c("rho","max_abs","max_frac_abs"),
                    reconstruction_edge="max_abs",fraction_denominators="worst",
                    fraction_rules="correlation_removed",character())
  name <- paste0(label,".tsv")
  compare_tables(paste0("29t_",label),new_table(name),old_table(name),key,numeric,atol=1e-12)
}
candidates <- new_table("fraction_regions.tsv.gz")
compare_tables("29t_fraction_regions",candidates,old_table("fraction_regions.tsv.gz"),region_key)
pooled <- new_rds("both_replicates")
stopifnot(identical(candidates$cell_type,pooled$cell_type),identical(candidates$bin_id,pooled$bin_id),
          all(candidates$all==pooled$spots))
repeatability <- new_table("repeatability.tsv")
original <- old_table("repeatability.tsv")
key <- c("cell","marker","min_spots")
compare_tables("29t_rank_repeatability",repeatability[,!"r"],original[,!"r"],key,"rho",
               atol=1e-12,thresholds=list(rho=0))
for (single in c(TRUE,FALSE)) {
  x <- repeatability[marker %in% markers==single]
  y <- original[marker %in% markers==single]
  compare_tables(paste0("29t_linear_repeatability_single_",single),x[,!"rho"],y[,!"rho"],key,
                 "r",atol=if (single) 8*2^-23 else 1e-12,thresholds=list(r=0))
}
catalog <- new_table("assigned_files.tsv")
receipts <- old_table("assigned_files.tsv")
stopifnot(all(vapply(catalog$path,sha256,character(1L))==catalog$sha),
          all(vapply(receipts$path,sha256,character(1L))==receipts$sha))
compare_tables("29t_assigned_files",catalog[,1:4],receipts[,1:4],"rep")
for (label in paste0("assigned_",0:2)) {
  y <- new_rds(label)
  original <- old_parquet(label)
  stopifnot(identical(y$bin_id,original$bin_id),identical(y$cell_type,original$cell_type))
  compare_tables(paste0("29t_",label),y,original,region_key,
                 grep("^(equal_cell__|cell_tri_)",names(y),value=TRUE),atol=1e-12)
}

