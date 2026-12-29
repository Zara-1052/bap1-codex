# 18_local_rna/section_18m_tile_balance.R
# Do tiles with both mark gains retain more RNA after balancing their baseline context?
# Unit    Weighted tile means in one held-out pair of adult libraries
# Inputs  18a,j windows and RNA matrices and 18e sample normalization
# Outputs 18_local_rna/tables/tile_balanced_*, tile_balance_* and tile_primary_weights.rds
# From research/R in mariner_env run   Rscript 18_local_rna/section_18m_tile_balance.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/tile_balance.R")
out <- "18_local_rna/tables"
x <- tile_panel(out)
values <- readRDS(file.path(out,"tile_rna.rds"))
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
sf <- meta$size_factor
subsets <- tile_subsets(x)
contexts <- c("distal","distal_outside_ring","distal_intergenic_2kb","distal_unique_intron")
designs <- c("fixed_context","add_chromatin","add_control_RNA")
metrics <- c("frag","frag_logmean","frag_meanlog","core500_logmean","core1000_logmean",
  "flank_logmean","focal_log","focal500_log","focal_diff","outward_log","outward250_log",
  "outward_diff","plus_step","minus_step","host_frag_meanlog","anti_frag_meanlog",
  "anti_core1000_logmean","anti_focal_log","junction","junction_logmean")

# 18m.1  Inspect the matched sets for the first held-out pair
# Training on the other six controls keeps this pair's baseline out of its
# own propensity model. Weight each dual-gain tile by 1−p, each other tile
# by p. The estimand can therefore change when common support changes.
idx <- which(x$gain11 & subsets$distal_outside_ring & (x$flag_both | x$flag_neither))
design <- tile_design(x[idx, ],values,idx,sf,"11","add_control_RNA",pair = 1L)
target <- x$flag_both[idx]
fit <- source_overlap_fit(design,target)
print(head(data.frame(x[idx,c("id","chrom","start","flag_both")],design[c("screen","RNA_frag")],weight = fit$weight)))
print(balance_statistics(fit$standardized,target,fit$weight))
print(balance_statistics(cbind(held_control_frag = values$frag[idx,1]/sf[1]),target,fit$weight))

# 18m.2  Compare the effects of accounting for chromatin and RNA separately
# The primary comparison includes sites with neither flag. At the first
# assignment, repeat the broader distal comparisons against each single flag.
# Require 15 tiles on each side before estimating a propensity model.
effects <- pairs <- balance <- primary_weights <- parameters <- list()
comparisons <- expand.grid(split = c("11","22"),direction = c("gain","loss"),subset = contexts,
                           reference = c("neither","k4_alone","ring_alone"),stringsAsFactors = FALSE) %>%
  filter(reference == "neither" | (split == "11" & subset %in% c("distal","distal_outside_ring")))
for (i in seq_len(nrow(comparisons))) {
  row <- comparisons[i, ]
  ref <- row$reference
  state <- x[[paste0(row$direction,row$split)]]
  mask <- state & subsets[[row$subset]] & (x$flag_both | x[[paste0("flag_",ref)]])
  idx <- which(mask)
  if (sum(x$flag_both[idx]) < 15 || sum(!x$flag_both[idx]) < 15) next
  keep <- row$subset == "distal_outside_ring" && row$split == "11" && ref == "neither"
  for (design in designs) {
    header <- data.frame(row[c("split","direction","subset")],contrast = paste0("both_minus_",ref),design,
                         row.names = NULL)
    result <- match_tiles(x,values,idx,sf,row$split,design,"both",ref,metrics,save_weights = keep)
    effects[[length(effects)+1L]] <- data.frame(header,result$effects)
    pairs[[length(pairs)+1L]] <- data.frame(header,result$pairs)
    balance[[length(balance)+1L]] <- data.frame(header,result$balance)
    parameters[[length(parameters)+1L]] <- data.frame(header,result$parameters)
    if (keep) primary_weights[[length(primary_weights)+1L]] <- data.frame(condition = row$direction,
                                                                     design,result$weights)
  }
  cat(row$split,row$direction,row$subset,ref,length(idx),"tiles\n")
}
effects <- bind_rows(effects)
pairs <- bind_rows(pairs)
balance <- bind_rows(balance)
primary_weights <- bind_rows(primary_weights)
parameters <- bind_rows(parameters)
print(effects %>% filter(split == "11",subset == "distal_outside_ring",group == "both_minus_neither",
                         metric == "frag_logmean") %>% select(direction,design,n_test,n_ref,effect,lo,hi))
readr::write_tsv(effects,file.path(out,"tile_balanced_effects.tsv.gz"),num_threads = 1)
readr::write_tsv(pairs,file.path(out,"tile_balanced_pairs.tsv.gz"),num_threads = 1)
readr::write_tsv(balance,file.path(out,"tile_balance_diagnostics.tsv.gz"),num_threads = 1)
readr::write_tsv(parameters,file.path(out,"tile_balance_fit.tsv.gz"),num_threads = 1)
saveRDS(primary_weights,file.path(out,"tile_primary_weights.rds"))
cat("Saved",nrow(effects),"paired summaries and",nrow(primary_weights),"individual weights to",out,"\n")
