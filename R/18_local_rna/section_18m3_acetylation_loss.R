# 18_local_rna/section_18m3_acetylation_loss.R
# Can the RNA assay detect a broader decrease where H3K27ac falls?
# Unit    Matched adult library pair, conditional on normal DNA trajectory
# Inputs  18a,j windows, chromatin and RNA matrices, 18e sample normalization
# Outputs 18_local_rna/tables/ac_balanced_effects.tsv, ac_balance_support.tsv and ac_fit.tsv.gz
# From research/R in mariner_env run   Rscript 18_local_rna/section_18m3_acetylation_loss.R

suppressPackageStartupMessages(library(dplyr))
source("18_local_rna/tile_balance.R")
out <- "18_local_rna/tables"
x <- tile_panel(out)
values <- readRDS(file.path(out,"tile_rna.rds"))
meta <- read.delim(file.path(out,"tile_normalization.tsv"))
metrics <- c("frag","frag_logmean","frag_meanlog","core1000_logmean","flank_logmean","focal_log",
             "outward_log","outward_diff","host_frag_meanlog","anti_frag_meanlog","junction_logmean")
subsets <- tile_subsets(x)[c("all","distal_outside_ring")]

# 18m3.1  Contrast the H3K27ac-loss screen with every other eligible tile
# The comparator can include an acetylation gain. There is no restriction
# on H3K4me3 or RING1B gain status. Balance context, control chromatin and
# the other six control RNA libraries in each fold, as in 18m.
summaries <- diagnostics <- parameters <- list()
for (fold in c("11","22")) {
  for (direction in c("gain","loss")) {
    for (subset in names(subsets)) {
      idx <- which(x[[paste0(direction,fold)]] & subsets[[subset]])
      result <- match_tiles(x,values,idx,meta$size_factor,fold,"add_control_RNA","ac_loss","no_ac_loss",metrics)
      header <- data.frame(split = fold,direction,subset)
      summaries[[length(summaries)+1L]] <- data.frame(header,rename(result$effects,n_loss = n_test,n_no_loss = n_ref))
      diagnostic <- support(result) %>% rename(ess_loss = ess_test,ess_no_loss = ess_ref,
        n_loss = n_test,n_no_loss = n_ref,max_abs_train_std_difference = max_difference)
      diagnostics[[length(diagnostics)+1L]] <- data.frame(header,diagnostic)
      parameters[[length(parameters)+1L]] <- data.frame(header,result$parameters)
      cat(fold,direction,subset,length(idx),"sites\n")
    }
  }
}
effects <- bind_rows(summaries)
balance <- bind_rows(diagnostics)

# 18m3.2  Contrast core abundance with local enrichment
# A similar decline in the flanks would indicate a wider change in RNA.
print(filter(effects,split == "11",group == "ac_loss_minus_no_ac_loss",subset == "distal_outside_ring",
             metric %in% c("frag_logmean","focal_log","host_frag_meanlog","anti_frag_meanlog")))
readr::write_tsv(effects,file.path(out,"ac_balanced_effects.tsv"),num_threads = 1)
readr::write_tsv(balance,file.path(out,"ac_balance_support.tsv"),num_threads = 1)
readr::write_tsv(bind_rows(parameters),file.path(out,"ac_fit.tsv.gz"),num_threads = 1)
cat("Saved H3K27ac comparisons and support for",nrow(balance),"held-out pairs to",out,"\n")
