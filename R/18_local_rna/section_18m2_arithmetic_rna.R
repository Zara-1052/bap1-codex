# 18_local_rna/section_18m2_arithmetic_rna.R
# Is the dual-mark contrast a consequence of balancing log counts without balancing mean RNA?
# Unit    Matched adult library pair, with a new propensity fit for each held-out pair
# Inputs  18a,j windows and RNA matrices, 18e sample normalization and 18m diagnostics
# Outputs 18_local_rna/tables/tile_raw_balanced_effects.tsv, tile_raw_balance_support.tsv and tile_raw_fit.tsv.gz
# From research/R in mariner_env run   Rscript 18_local_rna/section_18m2_arithmetic_rna.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/tile_balance.R")
out <- "18_local_rna/tables"
x <- tile_panel(out)
values <- readRDS(file.path(out,"tile_rna.rds"))
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
metrics <- c("frag","frag_logmean","frag_meanlog","focal_log","outward_log","outward_diff","anti_frag_meanlog")

# 18m2.1  Did the original weighting equalize control abundance?
# A few high-count tiles can shift a mean even when average log abundance
# is balanced. Inspect the held-out controls in the main comparison.
earlier <- read.delim(file.path(out,"tile_balance_diagnostics.tsv.gz"))
earlier <- earlier %>% filter(contrast == "both_minus_neither",subset == "distal_outside_ring",
                              design == "add_control_RNA",covariate == "held_control_frag")
print(earlier %>% group_by(split,direction) %>% summarise(before = mean(before),after = mean(after),.groups = "drop"))

# 18m2.2  Add arithmetic baseline levels alongside the log1p terms
# All RNA predictors are computed in the other six controls. The candidate
# and comparator sites are the same in the original and new fits.
summaries <- diagnostics <- parameters <- list()
for (fold in c("11","22")) {
  for (direction in c("gain","loss")) {
    idx <- which(x[[paste0(direction,fold)]] & x$distal & !x$ring_tested & (x$flag_both | x$flag_neither))
    result <- match_tiles(x,values,idx,meta$size_factor,fold,"arithmetic_RNA","both","neither",metrics)
    summaries[[length(summaries)+1L]] <- data.frame(split = fold,direction,
      rename(result$effects,n_both = n_test,n_neither = n_ref))
    diagnostic <- support(result) %>% select(pair,ess_both = ess_test,ess_neither = ess_ref,
       max_abs_train_std_diff = max_difference,held_control_fragment_difference)
    diagnostics[[length(diagnostics)+1L]] <- data.frame(split = fold,direction,diagnostic)
    parameters[[length(parameters)+1L]] <- data.frame(split = fold,direction,result$parameters)
    cat(fold,direction,length(idx),"sites\n")
  }
}
effects <- bind_rows(summaries)
balance <- bind_rows(diagnostics)
print(balance %>% group_by(split,direction) %>%
      summarise(min_ess = min(ess_both),mean_held = mean(held_control_fragment_difference),.groups = "drop"))
print(filter(effects,split == "11",group == "both_minus_neither"))
readr::write_tsv(effects,file.path(out,"tile_raw_balanced_effects.tsv"),num_threads = 1)
readr::write_tsv(balance,file.path(out,"tile_raw_balance_support.tsv"),num_threads = 1)
readr::write_tsv(bind_rows(parameters),file.path(out,"tile_raw_fit.tsv.gz"),num_threads = 1)
cat("Saved arithmetic-balance sensitivity for",nrow(balance),"held-out pairs to",out,"\n")
