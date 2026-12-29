# 60_composition/section_60h2_atac_targets.R
# Do the ATAC targets agree when each locus is scored before pooling?
# Unit    A selected peak class and window across the same eight adult pools
# Inputs  52e chromosome totals, 52f site summaries, 60f sample names and 60h targets
# Outputs 60_composition/tables/{atac_target_pools,atac_target_differences}.tsv
# From research/R in mariner_env run   Rscript 60_composition/section_60h2_atac_targets.R

suppressPackageStartupMessages(library(dplyr))
out <- "60_composition/tables"
earlier <- "52_neighbors/tables"
samples <- read.delim(file.path(out,"lab_samples.tsv"))
pools <- read.delim("51_dyads/tables/pools.tsv") %>% filter(stage == "adult")
stopifnot(identical(samples$sample_id,pools$sample_id))

# 60h2.1  Follow the first loss core through both sets of pool measurements
# S is all modified calls as a percentage of modified plus unmodified
# reads. The intersection requires the old grid and measured counts in
# all eight adult pools. The S0 through S7 columns sum locus percentages.
regions <- readRDS(file.path(earlier,"site_by_chr.rds")) %>%
  filter(support == "intersection",startsWith(panel,"atac_")) %>%
  mutate(panel = paste(panel,window,sep = "_"))
loss <- filter(regions,panel == "atac_loss_core")
print(select(loss,chrom,n,sites,S0,S4))
cat("Loss cores in the first control and mutant, percent\n")
print(colSums(loss[c("S0","S4")])/sum(loss$n))

# 60h puts the same weight directly on each occurrence of a CpG. Check
# named samples before deriving a contrast. Summing a repeated flank
# coordinate once would incorrectly count fewer positions here.
atlas <- read.delim(file.path(out,"lab_targets_mod.tsv")) %>%
  filter(startsWith(panel,"atac_"))
direct <- regions %>% group_by(panel) %>%
  summarise(across(S0:S7,sum),loci = sum(n),occurrences = sum(sites),.groups = "drop") %>%
  mutate(across(S0:S7, ~ .x/loci))
support <- inner_join(direct,atlas,by = "panel",relationship = "one-to-one")
bad <- filter(support,loci != n_loci | occurrences != n_sites)
if (nrow(bad)) {print(bad[1, ]);stop("Different sets of loci or CpGs")}
stopifnot(nrow(support) == 6L,nrow(support) == nrow(direct),nrow(support) == nrow(atlas))
pool_values <- lapply(seq_len(nrow(samples)),function(i) {
  data.frame(panel = support$panel,sample_id = samples$sample_id[i],
             condition = samples$condition[i],sex = samples$sex[i],batch = samples$batch[i],
             by_locus_pct = support[[paste0("S",i-1L)]],
             by_dyad_pct = support[[samples$label[i]]])
}) %>% bind_rows() %>% mutate(gap_pp = by_locus_pct-by_dyad_pct)

# 60h2.2  Preserve the publication precision of the first calculation
# The earlier comparison subtracted the weighted change from the effect
# printed to ten significant digits. Keep that difference and the one
# before formatting. Both changes are mutant minus matched control.
pairs <- pool_values %>%
  tidyr::pivot_wider(id_cols = c(panel,sex,batch),names_from = condition,
                     values_from = c(by_locus_pct,by_dyad_pct))
stopifnot(nrow(pairs) == 24L,!anyNA(pairs))
display <- read.delim(file.path(earlier,"site_results.tsv")) %>%
  filter(support == "intersection",metric == "S",startsWith(panel,"atac_")) %>%
  transmute(panel = paste(panel,window,sep = "_"),printed_pp = value)
effects <- pairs %>% group_by(panel) %>%
  summarise(locus_pp = mean(by_locus_pct_mutant-by_locus_pct_control),
            weighted_pp = mean(by_dyad_pct_mutant-by_dyad_pct_control),.groups = "drop") %>%
  inner_join(display,by = "panel",relationship = "one-to-one") %>%
  mutate(printed_gap_pp = printed_pp-weighted_pp,
         full_gap_pp = locus_pp-weighted_pp,sign_changed = sign(locus_pp) != sign(weighted_pp))
stopifnot(nrow(effects) == 6L)
print(as.data.frame(effects),digits = 12)
readr::write_tsv(pool_values,file.path(out,"atac_target_pools.tsv"))
readr::write_tsv(effects,file.path(out,"atac_target_differences.tsv"))
cat("Saved",nrow(pool_values),"pool means and",nrow(effects),"ATAC comparisons in",out,"\n")
