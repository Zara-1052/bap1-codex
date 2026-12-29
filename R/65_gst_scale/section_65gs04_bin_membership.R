# 65_gst_scale/section_65gs04_bin_membership.R
# Which 50 bp bins could determine each GST normalization?
# Unit    A bin in a chromosome-sized track, including partial terminal bins.
# Inputs  65gs02 peaks and manual masks, 22a chromatin classes and 04a lengths.
# Outputs 65_gst_scale/tables/ masks/{chrom}.rds, mask_summary.tsv and normalization_groups.tsv.
# From research/R in mariner_env run
# Rscript 65_gst_scale/section_65gs04_bin_membership.R

suppressPackageStartupMessages(library(dplyr))
source("65_gst_scale/signal_grid.R")
source("22_ubiquitin/bin_annotations.R")
peaks <- read_scale("scale_windows.rds")
manual <- read_scale("mask_intervals.tsv")
lib <- gst_libraries()
folder <- file.path(scale_tables,"masks")
dir.create(folder,recursive=TRUE,showWarnings=FALSE)

# 1. The scale audit includes the bin containing the numeric BED
# end of a manual exclusion. A peak's last covered base is instead
# end−1. Keep both choices and both copies of the mask separate.
make_mask <- function(d,chr,include_end=FALSE) {
  selected <- d[d$chrom==chr,]
  bed <- data.frame(start=selected$a,end=selected$b+as.integer(include_end))
  overlap_bins(bed,bins[chr])
}
inventory <- list()
for (chr in chromosomes) {
  original <- subset(manual,source=="repository")
  copy <- subset(manual,source=="on_drive")
  mask <- make_mask(original,chr,TRUE)
  independent <- make_mask(copy,chr,TRUE)
  half_open <- make_mask(original,chr,FALSE)
  up <- make_mask(peaks[peaks$up,],chr)
  all_peaks <- make_mask(peaks,chr)
  stopifnot(all(!up | all_peaks))
  # In the separate chromatin composition analysis labels 0–6
  # represent readable bins. X has no control chromatin label.
  label <- rep(7L,bins[chr])
  if (chr!="chrX") {
    measured <- readRDS(file.path("22_ubiquitin/tables/labels",paste0(chr,".rds")))$lab
    stopifnot(all(measured %in% 0:7),length(measured)<=bins[chr])
    label[seq_along(measured)] <- measured
  }
  inventory[[chr]] <- data.frame(chrom=chr,n=length(mask),manual=sum(mask),alternate=sum(independent),
    changed=sum(mask!=independent),half_open=sum(half_open),boundary=sum(mask!=half_open),
    up=sum(up),all=sum(all_peaks),readable=sum(label<7))
  saveRDS(list(manual=mask,independent=independent,half_open=half_open,up=up,all=all_peaks,
               readable=label<7),file.path(folder,paste0(chr,".rds")))
}
counts <- bind_rows(inventory)
print(counts)
print(colSums(counts[-1]))
write_precise(counts,file.path(scale_tables,"mask_summary.tsv"))

# 2. Grouping by date alone would combine P12 and adult libraries
# from April. Use the age and date combination as an alternative.
# Also test pooling the two primary adult collections, all three,
# or all thirty libraries. Save the exact sample roster for each.
age_batch <- paste(lib$stage,lib$batch,sep="_")
alternatives <- list(batch=lib$batch,age_batch=age_batch,
  adult_fall2025=ifelse(lib$batch %in% c("250724","250917"),"fall2025",age_batch),
  adult_all=ifelse(lib$stage=="adult","adult",age_batch),all30=rep("all",nrow(lib)))
sets <- list()
for (rule in names(alternatives)) {
  groups <- alternatives[[rule]]
  for (name in sort(unique(groups),method="radix")) {
    i <- which(groups==name)
    sets[[paste(rule,name)]] <- data.frame(grouping=rule,group=name,n_set=length(i),
        track=lib$track[i],library=i,roster=paste(i,collapse=","))
  }
}
membership <- bind_rows(sets)
print(membership %>% distinct(grouping,group,n_set,roster))
write_precise(membership,file.path(scale_tables,"normalization_groups.tsv"))
cat("Saved masks and",length(unique(membership$roster)),"distinct library sets in",scale_tables,"\n")
