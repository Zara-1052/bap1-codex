# 60_composition/section_60j_marker_selection.R
# Which tiles best separate each class from the other eleven in one reference half?
# Unit    A 2.5 kb tile eligible in a given class and preparation half
# Inputs  60d grid and 60i per-tile read totals and exclusions
# Outputs 60_composition/tables/{markers.tsv.gz,marker_sets.tsv,marker_weights.rds,marker_support.tsv}
# From research/R in mariner_env run   Rscript 60_composition/section_60j_marker_selection.R

suppressPackageStartupMessages(library(dplyr))
source("60_composition/library_grid.R")
source("60_composition/panel_weights.R")
out <- "60_composition/tables"
tiles <- readRDS(file.path(out,"marker_tiles.rds"))
reference <- load_grid()
requested <- 500L
strength <- 8

# 60j.1  Shrink each class toward the pooled rate of the same tile
# The target needs eight reads, the remaining classes fifty in total.
# Equal weight per other class prevents the most sampled class dominating.
# Preserve class order when adding the twelve estimates for tied scores.
marker_scores <- function(half) {
  methylated <- as.matrix(tiles[paste(cell_types,half,"m",sep = "_")])
  depth <- as.matrix(tiles[paste(cell_types,half,"n",sep = "_")])
  n <- rowSums(depth)
  center <- (rowSums(methylated)+.75)/(n+1)
  estimate <- (methylated+strength*center)/(depth+strength)
  all <- Reduce("+",lapply(seq_along(cell_types),function(i) estimate[,i]))
  k <- length(cell_types)
  contrast <- (k*estimate-all)/(k-1)
  colnames(contrast) <- colnames(depth) <- cell_types
  list(depth = depth,score = contrast,eligible = depth >= 8 & (n-depth) >= 50)
}
first <- marker_scores(0L)
usable <- which(first$eligible[,"Granule"])
example <- usable[which.min(first$score[usable,"Granule"])]
print(tiles[example,c("chrom","start","end","n","block","away","Granule_0_m","Granule_0_n")])
cat("First-half Granule score at example tile",first$score[example,"Granule"],"\n")

# 60j.2  Take the strongest tile in each 100 kb neighborhood
# Sort ties by genomic block and start, then retain 500 different blocks
# per list. Different lists and training halves can share positions.
marker_list <- function(s,half,name,population,arm) {
  eligible <- s$eligible[,name]
  if (population == "away") eligible <- eligible & tiles$away
  i <- which(eligible)
  sign <- if (arm == "low") -1L else 1L
  rank <- order(-sign*s$score[i,name],tiles$block[i],tiles$start[i],method = "radix")
  ordered <- i[rank]
  candidates <- ordered[!duplicated(tiles$block[ordered])]
  idx <- head(candidates,requested)
  stopifnot(length(idx) == requested,all(sign*s$score[idx,name] > 0))
  selected <- data.frame(tiles[idx,c("chrom","start","end","n","block","away")],
      score = s$score[idx,name],train_cov = s$depth[idx,name],train = half,target = name,population,arm,
      order = seq_along(idx),row.names = NULL)
  counts <- data.frame(train = half,target = name,population,arm,n_eligible = length(i),
      n_blocks = length(candidates),retained = length(idx),last_score = tail(selected$score,1))
  list(selected = selected,support = counts)
}
lists <- list()
for (half in 0:1) {
  current <- if (half == 0L) first else marker_scores(half)
  for (name in cell_types) {
    for (population in c("all","away")) {
      for (arm in c("low","high")) {
        lists[[length(lists)+1L]] <- marker_list(current,half,name,population,arm)
      }
    }
  }
}
markers <- bind_rows(lapply(lists,"[[","selected"))
support <- bind_rows(lapply(lists,"[[","support"))
print(filter(support,target == "Granule"))
readr::write_tsv(markers,file.path(out,"markers.tsv.gz"),num_threads = 1)
readr::write_tsv(support,file.path(out,"marker_support.tsv"),num_threads = 1)

# 60j.3  Divide each tile's weight equally over its supported dyads
# The paired marker lists are ordered by fold, class, universe and arm.
panel <- with(markers,paste(train,target,population,arm,sep = "_"))
groups <- metadata <- list()
# Order the fields before concatenation. Sorting a joined string would
# place MLI_Cdh22 before the MLI marker labels for this particular alphabet.
ordered <- with(markers,order(train,target,population,arm,method = "radix"))
for (label in unique(panel[ordered])) {
  chosen <- markers[panel == label, ]
  position <- grid_position(chosen$chrom,chosen$start)
  sites <- window_sites(reference,position,position+2500L,expected = chosen$n)
  groups[[label]] <- pooled_sites(label,sites)
  metadata[[label]] <- data.frame(groups[[label]]$info,chosen[1,c("train","target","population","arm")],row.names = NULL)
}
weights <- dyad_weights(groups,length(reference))
panels <- bind_rows(metadata)
saveRDS(weights,file.path(out,"marker_weights.rds"))
readr::write_tsv(panels,file.path(out,"marker_sets.tsv"),num_threads = 1)
cat(nrow(markers),"marker entries in",nrow(panels),"sets saved to",out,"\n")
