# 68_sites/linked_counts.R
# The genomic position is a zero-based forward C. In-memory row numbers
# and pool indices are one based. Every array keeps the original strand
# order in mm10, including the sequence inversions on chromosome 14.
source("53_sequence/window_groups.R")
source("68_nanopore/nano_inputs.R")
nano_site_tables <- "68_sites/tables"
linked_chrom <- function(chr) readRDS(file.path("68_sites/linked",paste0(chr,".rds")))
tail_sites <- function() readRDS("68_sites/tables/age_sites.rds")
tail_groups <- c("gain","loss","gain_both","gain_neither","gain_ac_loss","gain_ac","loss_ac_loss","loss_ac")
nano_groups <- c("all","stable",tail_groups,"ub_gain","ring_gain","P20_high","P20_low")
nano_screens <- do.call(rbind,lapply(nano_groups,function(group) {
  keys <- if (group %in% c("stable",tail_groups)) age_screens else "00"
  data.frame(group,split=keys,mask=paste(group,keys,sep="_"))
}))
tail_labels <- unlist(lapply(age_screens,function(s) paste(tail_groups,s,sep="_")))
held_pools <- function(key) {
  if (key=="00") return(matrix(1:16,nrow=4,byrow=TRUE))
  stopifnot(key %in% age_screens)
  age_roles(as.integer(substr(key,1,1)),as.integer(substr(key,2,2)),dna_pools())$test
}
# Require two eligible sites in the same tile after the site restriction.
# An unobserved site is never interpreted as unmethylated.
usable_sites <- function(region,eligible,minimum=2L) {
  eligible & tabulate(region[eligible],nbins=max(region))[region]>=minimum
}
# Each mouse has two technical runs. Add counts before constructing rates.
mouse_counts <- function(raw) {
  y <- raw[,c(1,3),, ,drop=FALSE]+raw[,c(2,4),, ,drop=FALSE]
  dimnames(y)[[2]] <- mouse_ids
  y
}
# A single thin library can disqualify a site. The positive-share
# condition applies separately to both strands of each pooled mouse.
smallest_depth <- function(x) {
  d <- matrix(x,nrow(x))
  Reduce(pmin,lapply(seq_len(ncol(d)),function(i) d[,i]))
}
