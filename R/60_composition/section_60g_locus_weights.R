# 60_composition/section_60g_locus_weights.R
# Which laboratory loci and dyads define the mixture constraints?
# Unit    A dyad occurrence within a locus, then its mass in one target set
# Inputs  34 regional bins, 40 spatial loci, 41 Frank anchors, 60d,f support
# Outputs 60_composition/tables/{target_sets*,target_windows.rds,weights_*.rds}
# From research/R in mariner_env run   Rscript 60_composition/section_60g_locus_weights.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/library_grid.R")
source("60_composition/panel_weights.R")
out <- "60_composition/tables"
reference <- load_grid()
available <- readRDS(file.path(out,"late_export_available.rds"))
frank_dir <- "41_development/tables/frank"
spatial_dir <- "40_spatial/panels"
regional <- "34_regional/tables/axis25_minimal.tsv.gz"

# 60g.1  Preserve assay-defined selections and original expected dyad counts
# Spatial positions come from laboratory ATAC, H2AK119ub, H3K27ac and
# H3K27me3. Frank DHS classes use the external H3K27ac labels instead.
assays <- list()
for (assay in c("atac","ub","ac","me3")) {
  peaks <- readRDS(file.path(spatial_dir,paste0(assay,"_metadata.rds")))
  retained <- peaks %>% filter(selected) %>% select(chrom,center,n_core,n_flank,direction)
  for (class in c("gain","loss","other")) {
    assays[[paste(assay,class,sep = "_")]] <- retained[retained$direction == class, ]
  }
}
anchors <- readRDS(file.path(frank_dir,"anchors.rds"))
for (window in c("core","near","local")) {
  q <- readRDS(file.path(frank_dir,paste0(window,".rds")))
  stopifnot(all(q$index_anchor == seq_len(nrow(anchors))-1L))
  anchors[[paste0("n_",window)]] <- q$ncg
}
anchors <- anchors %>% mutate(n_flank = n_local-n_near) %>% filter(distal,clean,n_core > 0,n_flank > 0)
for (name in c("Early","Late","Both","Neither")) {
  assays[[paste0("frank_",name)]] <- anchors[anchors$ac_class == name,c("chrom","center","n_core","n_flank")]
}

# 60g.2  Include the complete 5 by 5 regional comparison
# Quintile membership uses the existing paired 25 kb regional measurements.
# Check every position through the expected number of common CpGs.
regions25 <- read.delim(regional)
stopifnot(all(regions25$end-regions25$start == 25000L))
bins <- list()
for (u in 1:5) for (p in 1:5) {
  bins[[paste0("U",u,"_P",p)]] <- regions25[regions25$uq == u & regions25$pq == p,c("chrom","start","end","ncg")]
}
saveRDS(list(assays = assays,bins = bins),file.path(out,"target_windows.rds"))

# 60g.3  Trace a single loss peak through the paired windows
# The 401 bp core includes the center on both sides. The two flanks
# contain offsets −2000 through −501 and +501 through +2000.
example <- assays$atac_loss[1, ]
positions <- focal_positions(reference,example)
print(example)
print(data.frame(position = reference[positions$core$slot] %% chromosome_step,
           locus_weight = 1/positions$core$n,group_weight = 1/positions$core$n/nrow(assays$atac_loss)))

# 60g.4  Recompute for the changed availability of the integer release
# The original grid is not shortened. All missing observations receive
# zero weight, with each locus and both flanks renormalized independently.
for (kind in c("sum","mod")) {
  allowed <- if (kind == "sum") NULL else available
  groups <- pool_targets(reference,assays,bins,allowed)
  info <- bind_rows(lapply(groups,"[[","info"))
  matrix <- dyad_weights(groups,length(reference))
  if (kind == "mod") stopifnot(all(Matrix::colSums(matrix[!available, ,drop = FALSE]) == 0))
  print(head(info))
  name <- if (kind == "sum") "target_sets.tsv" else "target_sets_mod.tsv"
  readr::write_tsv(info,file.path(out,name),num_threads = 1)
  saveRDS(matrix,file.path(out,paste0("weights_",kind,".rds")),compress = FALSE)
  cat(kind,ncol(matrix),"panels,",length(matrix@x),"nonzero dyad weights saved to",out,"\n")
}
