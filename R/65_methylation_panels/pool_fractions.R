# 65_methylation_panels/pool_fractions.R
# Read only the adult measurements entering a given comparison. A
# fraction is defined over total_c, including untyped modified calls.
pool_genes <- function() read.delim(count_data,check.names=FALSE)
edge_genes <- function() {
  all <- read.delim(model_data,check.names=FALSE)
  edge <- all[all$method=="edgeR",c("source_idx","mark","q","beta","delta")]
  stopifnot(!anyDuplicated(edge[c("source_idx","mark")]))
  edge
}
within_pool <- function(d,sample,mark) {
  prefix <- paste0("evoC-Bap1-",sample,"_")
  numerator <- d[[paste0(prefix,mark)]]
  total <- d[[paste0(prefix,"total_c")]]
  stopifnot(length(total)==nrow(d),length(numerator)==nrow(d))
  numerator/total
}
paired_change <- function(d,pair,mark) {
  mut <- within_pool(d,paste0("mut-",pair),mark)
  ctrl <- within_pool(d,paste0("ctrl-",pair),mark)
  100*(mut-ctrl)
}
