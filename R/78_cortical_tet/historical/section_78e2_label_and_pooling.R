# 78_cortical_tet/historical/section_78e2_label_and_pooling.R
# Did the old group label or an arbitrary early-pool pairing change the regional result?
# Unit: a region class and one original genotype contrast.
# Inputs: 78e historical probes, retained sample means and full-interval results.
# Outputs: 78_cortical_tet/historical/{initial_groups,labels_only}.tsv.gz
# and early_interval_changes.tsv
# Working directory: research/R
# Rscript 78_cortical_tet/historical/section_78e2_label_and_pooling.R

suppressPackageStartupMessages(library(dplyr))
source("78_cortical_tet/comparing_assays.R")
source("shared/precision.R")
folder <- array_path("historical")
effects <- data.table::fread(file.path(folder,"cortex_groups.tsv.gz"),data.table=FALSE,na.strings="NA")

# 1. At P12 two animals of a given sex were not matched across
# genotypes. The earlier code nevertheless paired pool 1 with pool
# 1 and so on. Restore this interval before auditing the labels.
i <- which(effects$assay=="EK")
early <- effects[i, ]
paired <- lapply(seq_len(nrow(early)),function(j) {
  wt <- unlist(early[j,paste0("ctrl",0:3)],use.names=FALSE)
  ko <- unlist(early[j,paste0("mut",0:3)],use.names=FALSE)
  assay_interval(ko,wt,"paired")
})
changes <- early %>% transmute(group,mark,n,effect,adjusted_lower=lo,adjusted_upper=hi,
        paired_lower=vapply(paired,"[[",0.0,"lo"),paired_upper=vapply(paired,"[[",0.0,"hi"),
        excludes_before=paired_lower*paired_upper>0,excludes_after=adjusted_lower*adjusted_upper>0)
print(count(changes,excludes_before,excludes_after))
print(filter(changes,excludes_before!=excludes_after) %>% head())
write_precise(changes,file.path(folder,"early_interval_changes.tsv"))
labels_only <- effects
labels_only$lo[i] <- changes$paired_lower
labels_only$hi[i] <- changes$paired_upper
write_precise(labels_only,file.path(folder,"labels_only.tsv.gz"))

# 2. The first export called both all probes and all eligible
# gene-overlapping probes 'all'. Its row count n separates the two.
initial <- labels_only
initial$group[initial$group=="all_sites"] <- "all"
print(filter(initial,group=="all",mark=="h",assay=="Hxd") %>% select(group,n,ctrl,mut,effect))
write_precise(initial,file.path(folder,"initial_groups.tsv.gz"))
cat("Original labels and P12 uncertainty retained under",folder,"\n")
