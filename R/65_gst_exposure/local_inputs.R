# 65_gst_exposure/local_inputs.R
# Shared measurements for the adult gene-body and count-based checks.
# Region keys retain the supplied end until the explicit GTF correction.
source("65_gst_genes/gene_inputs.R")
source("shared/intervals.R")
dir.create(local_tables,showWarnings=FALSE,recursive=TRUE)
old_counts <- "07_regional_counts/historical"
new_counts <- "07_regional_counts/tables"
revised <- "09_endpoint_effects/tables"
region_key <- c("gene","chrom","start","end")
read_local <- function(file) read_gst(file,local_tables)
old_genes <- function() read_gst("adult_genes_records.tsv.gz",old_counts)
new_genes <- function() as.data.frame(read_gst("adult_genes.rds",new_counts))
chromosome_masks <- function() {
  paths <- file.path(assay_root,c("tads/cre_artifact_blacklist.bed","abc/reference/mm10_merged_blacklist.bed"))
  masks <- lapply(paths,function(path) data.table::fread(path,header=FALSE,select=1:3,
      col.names=c("chrom","start","end"),data.table=FALSE))
  names(masks) <- c("cre","artifact")
  masks
}
# The legacy report checks use eight pools and treat sex and batch
# as matching factors. Sort by sex first, preserving that order below.
adult_pools <- function() {
  x <- read_gst("adult_samples.tsv",new_counts)
  stopifnot(nrow(x)==8L,!anyDuplicated(x$sample_id),all(with(x,table(sex,batch,condition))==1L))
  x[order(x$condition,x$sex,x$batch),]
}
