# 20_fragments/site_inputs.R
# Choose between R reconstructions and supplied data without changing
# row numbers. The original row order is part of the locus key.
anchor_table <- function(panel,columns,source=Sys.getenv("BAP1_ANCHOR_SOURCE","rebuilt")) {
  if (source=="rebuilt") {
    path <- switch(panel,frank="41_development/tables/frank/anchors.rds",
                   lineage="42_lineage/tables/anchors.rds",atac="40_spatial/panels/atac_metadata.rds",
                   ub="40_spatial/panels/ub_metadata.rds")
    x <- readRDS(path)
    if (!all(columns %in% names(x))) stop("Missing ",paste(setdiff(columns,names(x)),collapse=", ")," in ",path)
    return(as.data.frame(x)[,columns,drop=FALSE])
  }
  if (source!="retained") stop("Specify rebuilt or retained for BAP1_ANCHOR_SOURCE")
  retained <- file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained")
  key <- switch(panel,frank="development/frank/anchors.parquet",lineage="lineage/loci/anchors.parquet",
                atac="spatial/atac.parquet",ub="spatial/ub.parquet")
  read_parquet(file.path(retained,key),columns)
}

# Near windows are the same ±500 bp requests as the midpoint comparison.
# Only the ordered source key and nominated independent signal columns
# enter the library-registration diagnostic in 20f.
near_table <- function(panel,tracks,source=Sys.getenv("BAP1_ANCHOR_SOURCE","rebuilt")) {
  fields <- c("index_anchor", tracks)
  if (source=="rebuilt") {
    path <- switch(panel,frank="41_development/tables/frank/near.rds",lineage="42_lineage/tables/near.rds")
    return(as.data.frame(readRDS(path))[,fields,drop=FALSE])
  }
  if (source!="retained") stop("Specify rebuilt or retained for BAP1_ANCHOR_SOURCE")
  folder <- switch(panel,frank="development/frank",lineage="lineage/loci")
  read_parquet(file.path(Sys.getenv("BAP1_WORK","/data2/codex/work"),"retained",folder,"near.parquet"),fields)
}
