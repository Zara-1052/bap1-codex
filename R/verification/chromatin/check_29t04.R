# 29t04 must reproduce all 188,430 profile rows. Field order, counts,
# stored medians (including single-precision rounding), threshold fractions
# and float32-derived equal-cell fractions must match exactly here.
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

for (x in profile_names) {
  y <- new_rds(x)
  reference <- old_parquet(x)
  stopifnot(identical(y$bin_id,reference$bin_id),identical(y$cell_type,reference$cell_type))
  compare_tables(paste0("29t_",x),y,reference,region_key)
  sample <- as.data.table(y)[cell_type=="Granule" & complete==TRUE & autosome==TRUE]
  stopifnot(min(sample$spots)>0L,!anyDuplicated(sample,by=c("chrom","start")),
            all(sample$start%%200000L==0L),all(sample$end-sample$start==200000L))
  cat(x,"complete granule regions",nrow(sample),"spot range",range(sample$spots),"\n")
}

