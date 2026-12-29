# 18_local_rna/section_18k_tile_effects.R
# Outside tested RING1B peaks, does dual-mark gain imply more local RNA?
# Unit    A mean over disjoint 500 bp cores, compared in seven adult library pairs
# Inputs  18a,j windows, gene assignments and RNA, 18e library scales
# Outputs 18_local_rna/tables/tile_main_effects.tsv.gz and tile_libraries.tsv.gz
# From research/R in cleave run   Rscript 18_local_rna/section_18k_tile_effects.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/paired_contrasts.R")
source("18_local_rna/tile_groups.R")
out <- "18_local_rna/tables"
x <- tile_panel(out)
values <- readRDS(file.path(out,"tile_rna.rds"))
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
stopifnot(identical(colnames(values$frag),meta$public_name))
folds <- c("11","22","12","21")
subsets <- tile_subsets(x)
flags <- tile_flags(x)
primary_flags <- c("both","k4_alone","ring_alone","neither")
stopifnot(all(rowSums(as.data.frame(flags[primary_flags])) == 1L))

# 18k.1  Compare double gain with neither gain in the first screen
# Here gain11 means a normal developmental DNA increase of at least 20 pp.
# A positive chromatin flag requires a mutant increase >0.5 log2 and at
# least ten pooled fragments in 1 kb. The acetylation-loss flag overlaps
# those groups. It has its own comparison with all other windows.
tested <- x$gain11 & subsets$distal_outside_ring
both <- which(tested & flags$both)
neither <- which(tested & flags$neither)
group_total <- function(i) log2(colMeans(scaled(values$frag[i, ],meta$size_factor)))
log_means <- rbind(both = group_total(both),neither = group_total(neither))
cat(length(both),"dual gains,",length(neither),"neither\n")
print(paired_effects(rbind(log_means,both_minus_neither = log_means[1, ]-log_means[2, ])))

# 18k.2  Keep each scale and weighting unit distinct
# Controls define four overlapping discovery assignments. The 11 and
# 22 splits receive additional weighting and normalization sensitivities.
main <- expand.grid(split = folds,direction = c("gain","loss"),subset = names(subsets),
                    unit = "tile",normalization = "size_factor",stringsAsFactors = FALSE)
main_result <- compare_tile_groups(x,values,meta,main)
effects <- main_result$effects
libraries <- main_result$libraries
print(filter(effects,split == "11",subset == "distal_outside_ring",unit == "tile",normalization == "size_factor",
             flag %in% c("both","neither","ac_loss"),metric %in% c("frag_logmean","focal_log")))
readr::write_tsv(effects,file.path(out,"tile_main_effects.tsv.gz"),num_threads = 1)
readr::write_tsv(libraries,file.path(out,"tile_libraries.tsv.gz"),num_threads = 1)
cat("Saved",nrow(effects),"effects and",nrow(libraries),"library outcomes to",out,"\n")
