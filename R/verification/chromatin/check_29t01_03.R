# Verification of the 29t01–03 profiles and independent field counts.
# Require identical decoded binary values in all four original Parquets.
# Only the text export of proportions and rank correlations involves a
# decimal round trip and different rank summation, bounded by 1e-12.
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

for (x in c("bins","loci","median","fraction")) {
  y <- new_rds(x)
  reference <- old_parquet(x)
  keys <- switch(x,bins="bin_id",loci="locus",region_key)
  stopifnot(all(vapply(keys,function(k) identical(as.character(y[[k]]),as.character(reference[[k]])),logical(1))))
  compare_tables(paste0("29t_",x),y,reference,keys)
}
compare_tables("29t_cells",new_table("cells.tsv"),old_table("cells.tsv"),c("cell_type","leiden","rep","fov"))
compare_tables("29t_markers",new_table("markers.tsv"),old_table("markers.tsv"),"Target")
compare_tables("29t_text_bins",new_table("bins.tsv.gz"),old_table("bins.tsv.gz"),"bin_id",
               c("probe_fraction","pct_gc"),atol=1e-14)
compare_tables("29t_marker_summary",new_table("marker_summary.tsv"),old_table("marker_summary.tsv"),
               c("cell_type","marker"),c("median_z","iqr","median_fraction","rho"),atol=1e-12)
field <- rbindlist(lapply(1:2,function(i)old_table(paste0("spots_rep",i,".tsv"))))
missing <- rbindlist(lapply(1:2,function(i)old_table(paste0("spots_na_rep",i,".tsv"))))
checks <- new_table("fields.tsv")
setnames(checks,c("raw_rows_reported","unassigned_reported","doublet_reported"),c("n","unassigned","doublet"))
compare_tables("29t_fields",checks,field[,names(checks),with=FALSE],c("rep","fov"))
compare_tables("29t_missing",new_table("missing.tsv"),missing,c("rep","fov"))
print(new_table("spot_membership.tsv")[known_type==TRUE & known_bin==TRUE,.(spots=sum(spots)),by=assigned])

