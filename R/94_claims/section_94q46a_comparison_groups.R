# 94_claims/section_94q46a_comparison_groups.R
# Does “most” or “least” refer to all groups or a named subset?
# Unit    One adult cerebellar pair, RING1B library or calibrated ESC replicate
# Inputs  25h cross-class effects, 92o overlay revision, 25 RING1B, 27 ESC
# Outputs 94_claims/tables/first/ with contrasts by pair and membership definitions
# From research/R run   Rscript 94_claims/section_94q46a_comparison_groups.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/first"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
earlier <- "25_assays/tables"
recount <- "92_provenance/tables/overlay/assays"
cells <- "excess/cell_diagnostic_reported.tsv"
esc <- read.delim("27_esc/tables/composition/nonvector/pair_effects.tsv")
ring <- read.delim(file.path(earlier,"ring/ring1b_raw_enrichment.tsv"))

# 94q46a.1  Within H3K27me3-only domains, split by the H2AK119ub call
# “None” means outside the peak table. The below-threshold group is
# tracked separately. A more negative change among losses would give
# a negative down-minus-none contrast.
joint <- bind_rows(previous = read.delim(file.path(earlier,cells)),
       workbook = read.delim(file.path(recount,cells)), .id = "version")
comparisons <- joint %>% filter(assay == "H3K27me3_adult", startsWith(quantity,"me3_only__")) %>%
   mutate(overlay = sub("^me3_only__","",quantity)) %>%
   select(version, pair, overlay, raw) %>%
   tidyr::pivot_wider(names_from = overlay, values_from = raw) %>%
   mutate(down_minus_none = down - none, down_minus_invariant = down - invariant)
print(comparisons)
write_precise(comparisons,file.path(out,"me3_within_domains.tsv"))

# 94q46a.2  Check the second numbered control in its own preparation
# The RING1B control enrichment over Hox is a ratio against territory.
# The strong reference value lowers the paired relative change.
library <- ring %>% mutate(group = if_else(grepl("ctrl", sample), "ctrl", "mut"),
    pair = as.integer(sub("^.*([0-9])$", "\\1", sample))) %>%
  select(date, pair, group, e_hox, e_quiet) %>%
  tidyr::pivot_wider(names_from = group, values_from = c(e_hox, e_quiet)) %>%
  mutate(raw_hox = log2(e_hox_mut / e_hox_ctrl))
print(library)
write_precise(library,file.path(out,"Hox_enrichment_by_pair.tsv"))

# 94q46a.3  Test the ordering in the three named classes first
# Adding bivalent promoters, other ub sites and flanks changes the
# comparison. The fold here includes the input adjustment to the
# spike reference. The read-share change alone cannot express it.
groups <- c("me3_only","active","quiet")
extended <- c(groups,"bivalent","ub_other","flank")
pair_effects <- esc %>% filter(mark == "ub", mode == "all", mask == "esc",
                               group %in% c(extended,"readable")) %>%
   transmute(pair, group, share = log2_share, calibrated = log2_rx,
             fold = 2^calibrated, all_reads = group == "readable")
order_by_fold <- function(sets) {
  pair_effects %>% filter(group %in% sets) %>% group_by(pair) %>%
    mutate(rank = min_rank(fold)) %>% arrange(pair, rank) %>% ungroup()
}
ranked <- bind_rows(named = order_by_fold(groups), extended = order_by_fold(extended), .id = "classes")
print(filter(ranked, rank == 1L))
print(filter(pair_effects,all_reads))
write_precise(pair_effects,file.path(out,"ESC_ub_estimates.tsv"))
write_precise(ranked,file.path(out,"ESC_ub_ranks.tsv"))
cat("Saved pair and class comparisons in",out,"\n")
