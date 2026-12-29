# Verify row identities, gene marker columns, positive counts and all
# continuous summaries. 49- and 400-value reductions differ by enough for
# roundoff at 1e-12 on means and 1e-10 on near-constant markers. The
# number of integer-like rows and every cutoff decision must match exactly.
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

x <- new_table("granule_mrna.tsv.gz")
ref_cells <- old_table("granule_mrna.tsv.gz")
stopifnot(identical(names(x),names(ref_cells)))
compare_tables("29t_granule_cells",x,ref_cells,identity_fields,
  setdiff(names(x),c(identity_fields,"leiden","batch","doublet","n_nonzero","n_positive")),
  atol=1e-12,rtol=1e-14)
for (type in c("groups","markers","scale","distribution")) {
  name <- paste0("granule_",type,".tsv")
  d <- new_table(name)
  key <- switch(type,groups=c("rep","fov","leiden"),markers=c("rep","fov","marker"),
                 scale=c("transform","cluster"),distribution=c("rep","fov","cluster"))
  continuous <- switch(type,
     groups=c("nuc_volume(um3)","n_positive","n_nonzero","total_signal","x","y","z"),
     markers=c("mean0","mean1","mean_diff","sd","standardized","median0","median1","zero0","zero1"),
     scale=c("median","min","max","mean","sd","constant_fraction","zero_rate"),
     distribution=c("nuclear_volume",grep("_median$",names(d),value=TRUE)))
  compare_tables(paste0("29t_granule_",type),d,old_table(name),key,continuous,atol=1e-10,rtol=1e-14)
}

