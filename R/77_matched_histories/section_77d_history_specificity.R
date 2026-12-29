# 77_matched_histories/section_77d_history_specificity.R
# Is the Purkinje history effect larger, and is it sensitive to read quality?
# Unit: a paired contrast of spatial history differences.
# Inputs: 77a lab and TKO variant bins, 77c resamples, 74b WT counts and 72a draws.
# Outputs: 77_matched_histories/tables/history_{primary,alternate}_effects.tsv,
# history_alternate_support.tsv and alternate_weights.tsv.gz
# Working directory: research/R
# Rscript 77_matched_histories/section_77d_history_specificity.R

suppressPackageStartupMessages(library(dplyr))
source("77_matched_histories/lab_contrasts.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
saved <- readRDS(file.path(history_tables,"initial_resamples.rds"))
lab <- readRDS(file.path(history_tables,"history_primary_bins.rds"))
variant <- readRDS(file.path(history_tables,"history_alternate_bins.rds"))
bins <- direct_sums("bins")
draws <- rbind(observed=rep(1,19L),pc_draws())

# 1. A positive result here means the separation by PC ATAC is
# larger than the separation by H3K27ac. Compare sampled contrasts
# in the same chromosome draws, and the four lab pool pairs directly.
primary <- list()
for (policy in names(saved)) {
  original <- bind_rows(lapply(saved[[policy]],"[[","summary"))
  extension <- contrast_definitions(saved[[policy]])
  primary[[policy]] <- bind_rows(original,extension)
}
standard <- bind_rows(primary)
print(filter(standard,mode=="r1",late=="pc_split",mark=="h",source %in% c("lab","pc_vs_mean")))
write_precise(standard,file.path(history_tables,"history_primary_effects.tsv"))

# 2. Only the two TKO assays change. A new TKO coverage pattern
# changes the common reference distribution, so recompute the weights
# for all groups, including the unchanged lab pools. This test uses
# observed C frequencies, without subtracting any P7 estimate.
base <- bins %>% filter(mode=="r1",group %in% history_names)
unchanged <- select(base,-tkOx_n,-tkOx_c,-tkBs_n,-tkBs_c)
effects <- support <- weights <- list()
for (rule in c("all","late","late_q20")) {
  tko <- variant[variant$quality==rule, ]
  missing <- anti_join(unchanged,tko,by=history_keys)
  extra <- anti_join(tko,unchanged,by=history_keys)
  if (nrow(missing)+nrow(extra)) {print(head(bind_rows(missing,extra)));stop("Quality support changed keys")}
  alternative <- inner_join(unchanged,tko,by=history_keys,relationship="one-to-one")
  result <- joint_responses(alternative,lab,"r1",rule,draws)
  within <- bind_rows(lapply(result$records,"[[","summary"))
  effects[[rule]] <- bind_rows(within,contrast_definitions(result$records))
  support[[rule]] <- result$support
  weights[[rule]] <- result$weights
}
sensitivity <- bind_rows(effects)
print(bind_rows(standard,sensitivity) %>% filter(mode=="r1",mark=="h",source=="pc_vs_mean",
             other %in% c("pc_early","gc_late_split")) %>%
           select(quality,late,other,difference,lo,hi))
write_precise(sensitivity,file.path(history_tables,"history_alternate_effects.tsv"))
write_precise(bind_rows(support),file.path(history_tables,"history_alternate_support.tsv"))
write_precise(bind_rows(weights),file.path(history_tables,"alternate_weights.tsv.gz"))
cat(nrow(standard),"Q20 and",nrow(sensitivity),"alternative comparisons in",history_tables,"\n")
