# 60_composition/section_60k2_held_out_markers.R
# Do the nominated markers still separate the classes in the other reference half?
# Unit    A target panel or marker list in one cell class or lab pool
# Inputs  60f laboratory DNA, 60j selected markers and 60k class projections
# Outputs 60_composition/tables/{reference_targets,reference_markers,lab_markers}_* and P12_marker_profiles.tsv
# From research/R in mariner_env run   Rscript 60_composition/section_60k2_held_out_markers.R

suppressPackageStartupMessages({library(Matrix);library(dplyr)})
source("60_composition/panel_scores.R")
out <- "60_composition/tables"
profiles <- "60_composition/projections"
samples <- read.delim(file.path(out,"lab_samples.tsv"))
w <- readRDS(file.path(out,"marker_weights.rds"))
info <- read.delim(file.path(out,"marker_sets.tsv"))
stopifnot(identical(info$panel,colnames(w)))

# 60k2.1  Match each marker list to the other preparation half
# Keep the three target estimates per class separate. Pooled reference
# counts test transfer across panels. The halves diagnose stability.
for (kind in c("sum","mod")) {
  source <- lapply(categories,function(label) readRDS(file.path(profiles,paste0(label,"_",kind,".rds"))))
  targets <- bind_rows(lapply(source,"[[","targets"))
  markers <- bind_rows(lapply(source,"[[","markers"))
  stopifnot(all(markers$half+markers$train == 1L),!anyDuplicated(markers[c("panel","type")]),
            !anyDuplicated(targets[c("panel","type","half")]),
            all(is.finite(markers$calibrated)),all(is.finite(targets$calibrated)))
  print(markers %>% group_by(type) %>% summarise(median_support = median(support),.groups = "drop"))

  # A useful marker should retain different modification in its target
  # class even though no preparation contributed to both selection and test.
  differences <- markers %>% filter(type %in% cell_types,population == "away") %>%
       group_by(target,arm,type) %>% summarise(pp = mean(calibrated),.groups = "drop") %>%
       tidyr::pivot_wider(names_from = arm,values_from = pp) %>% mutate(low_minus_high = low-high)
  print(filter(differences,target == type))
  readr::write_tsv(differences,file.path(out,paste0("marker_separation_",kind,".tsv")),num_threads = 1)
  readr::write_tsv(targets,file.path(out,paste0("reference_targets_",kind,".tsv")),num_threads = 1)
  readr::write_tsv(markers,file.path(out,paste0("reference_markers_",kind,".tsv")),num_threads = 1)

  # 60k2.2  Preserve the individual lab pools for constrained fits
  lab <- genotype_summary(info,lab_levels(w,kind))
  readr::write_tsv(lab,file.path(out,paste0("lab_markers_",kind,".tsv")),num_threads = 1)
}
early <- early_summary(info,w,samples)
readr::write_tsv(early,file.path(out,"P12_marker_profiles.tsv"),num_threads = 1)
cat("Saved target profiles and held-out estimates on",nrow(info),"marker sets to",out,"\n")
