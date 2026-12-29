# 60_composition/section_60l2_missing_positions.R
# Where do the 27 absent adult-export positions affect the atlas comparison?
# Unit    A target or marker panel, then a matched set of adult lab pools
# Inputs  60f availability, 60g target weights, 60j marker weights, 60l shared-position weights
# Outputs 60_composition/tables/{composition_support,shared_dyad_references,shared_dyad_lab_*}.tsv
# From research/R in mariner_env run   Rscript 60_composition/section_60l2_missing_positions.R

suppressPackageStartupMessages({library(Matrix);library(dplyr)})
source("60_composition/panel_scores.R")
out <- "60_composition/tables"
available <- readRDS(file.path(out,"late_export_available.rds"))
shared <- "60_composition/shared"
labels <- c("all12","six","six_half0","six_half1","nine")
panels <- setNames(lapply(labels,function(tag) readRDS(file.path(shared,paste0(tag,".rds")))),labels)
references <- bind_rows(lapply(panels,"[[","reference"))
readr::write_tsv(references,file.path(out,"shared_dyad_references.tsv"),num_threads = 1)

# 60l2.1  Find missing weight in the original support definitions
# Only nonzero assigned mass can affect a panel estimate. Recompute
# affected targets in 60g. Do not subtract a whole locus for a single
# missing observation unless no eligible dyad remains.
mass <- function(tag,w) {
  excluded <- Matrix::colSums(w[!available, ,drop = FALSE])
  data.frame(tag,panel = colnames(w),missing_mass = as.numeric(excluded),row.names = NULL)
}
targets <- mass("weights",readRDS(file.path(out,"weights_sum.rds")))
markers <- mass("marker_weights",readRDS(file.path(out,"marker_weights.rds")))
strict <- bind_rows(lapply(labels,function(tag) mass(tag,panels[[tag]]$weights)))
support <- bind_rows(targets,markers,strict)
print(filter(support,missing_mass > 0))
readr::write_tsv(support,file.path(out,"composition_support.tsv"),num_threads = 1)
stopifnot(all(markers$missing_mass == 0),all(strict$missing_mass == 0))

# 60l2.2  Recompute the lab contrasts on the shared dyads
# Include the common-coverage restriction before comparing cell classes
# with the lab. These sparse matrices are unaffected by the 27 changes.
for (kind in c("sum","mod")) {
  values <- lapply(panels,function(target) matrix(0,ncol(target$weights),8L))
  for (i in 1:8) {
    fraction <- read_lab(kind,i)
    fraction[!available & kind == "mod"] <- 0
    for (tag in labels) values[[tag]][,i] <- panel_levels(panels[[tag]]$weights,fraction)
  }
  results <- bind_rows(lapply(labels,function(tag) {
    metadata <- panels[[tag]]$reference %>% filter(type == "Granule") %>% select(-type,-observed)
    genotype_summary(metadata,values[[tag]])
  }))
  print(results %>% filter(panel == "atac_loss_core") %>% select(support,n_loci,n_sites,control,mutant,delta))
  readr::write_tsv(results,file.path(out,paste0("shared_dyad_lab_",kind,".tsv")),num_threads = 1)
}
cat("Saved missing support and both matched laboratory comparisons to",out,"\n")
