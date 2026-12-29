# 18_local_rna/section_18y4_selection_or_batch.R
# If the selecting pools change, does the larger apparent DNA deficit follow them?
# Unit    One control-defined population and the two adult batch estimates
# Inputs  18a windows and 18y3 pool percentages from integer measurements
# Outputs 18_local_rna/audit/selection_vs_batch.tsv and selection_decomposition.tsv
# From research/R in cleave run   Rscript 18_local_rna/section_18y4_selection_or_batch.R

suppressPackageStartupMessages(library(dplyr))
out <- "18_local_rna/audit"
d <- readRDS("18_local_rna/tables/windows.rds")
totals <- read.delim(file.path(out,"tile_T_L2.tsv.gz"))
stopifnot(identical(totals$row,seq_len(nrow(d))-1L))
b1 <- with(totals,((T12-T8)+(T14-T10))/2)
b2 <- with(totals,((T13-T9)+(T15-T11))/2)
cat("Maximum absolute difference from stored total_adult22",max(abs(b1-d$total_adult22)),"pp\n")

# 18y4.1  Exchange the selecting and held-out batches
# If this were entirely a selection effect, the selecting-minus-held
# difference should have the same sign after the assignment is reversed.
rows <- list()
for (fold in c("11","22")) {
  gain <- d[[paste0("gain",fold)]]
  subsets <- list(all_gain = gain,gain_distal_outside_ring_dual = gain & d$distal & !d$ring_tested & d$flag_both,
                  all_loss = d[[paste0("loss",fold)]])
  for (subset in names(subsets)) {
    idx <- subsets[[subset]]
    first <- mean(b1[idx])
    second <- mean(b2[idx])
    selecting <- if (fold == "11") first else second
    held <- if (fold == "11") second else first
    rows[[length(rows)+1L]] <- data.frame(split = fold,subset,n = sum(idx),selecting_batch = selecting,
       held_batch = held,batch1 = first,batch2 = second,selecting_minus_held = selecting-held)
  }
}
comparisons <- bind_rows(rows)

# 18y4.2  Separate a common selection term and a batch-specific component
# If selection has similar size on both assignments, the two gaps are
# approximately S+B and S−B. The populations differ, so this decomposition
# is a descriptive sensitivity with an explicit equal-selection assumption.
components <- comparisons %>% group_by(subset) %>%
  summarise(gap_11 = selecting_minus_held[split == "11"],gap_22 = selecting_minus_held[split == "22"],
            shared_selection = (gap_11+gap_22)/2,batch1_minus_batch2 = (gap_11-gap_22)/2,.groups = "drop")
print(comparisons)
print(components)
readr::write_tsv(comparisons,file.path(out,"selection_vs_batch.tsv"),num_threads = 1)
readr::write_tsv(components,file.path(out,"selection_decomposition.tsv"),num_threads = 1)
cat("Saved both selection directions and the additive illustration to",out,"\n")
