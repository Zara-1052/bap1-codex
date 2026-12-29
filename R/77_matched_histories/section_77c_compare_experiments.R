# 77_matched_histories/section_77c_compare_experiments.R
# Do Bap1 and Tet deletion both distinguish the same developmental histories?
# Unit: the genotype effect at the core minus flanks in two histories.
# Inputs: 74b PC strata, 77a lab strata, 71d pools and 72a draws.
# Outputs: 77_matched_histories/tables/{initial_effects,history_primary_support}.tsv,
# primary_weights.tsv.gz, initial_resamples.rds and assay_example.rds
# Working directory: research/R
# Rscript 77_matched_histories/section_77c_compare_experiments.R

suppressPackageStartupMessages(library(dplyr))
source("77_matched_histories/lab_contrasts.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
bins <- direct_sums("bins")
sites <- readRDS(file.path(history_tables,"history_primary_bins.rds"))
draws <- rbind(observed=rep(1,19L),pc_draws())
pools <- pc_libraries()
conditions <- paired_histories()

# 1. Use late and early Purkinje accessibility first. After selecting
# bins present in both studies, each laboratory group gets the same
# reference spectrum. The R1 set does not change the age labels.
eligible <- bins %>% filter(group %in% history_names)
x <- filter(eligible,mode=="r1")
groups <- c("pc_late","pc_early")
joint <- paired_rates(x,sites,groups,draws)
print(data.frame(cell_labels(groups,c("core","flank"),"lab"),
          eligible=joint$fit$lab_n,used=joint$fit$lab_used,effective=joint$fit$approximate))
saveRDS(joint,file.path(history_tables,"assay_example.rds"))

# 2. The laboratory comparison has four differences by sex and
# batch. In the TKO an equal mean of the WT fractions still gives
# only one TKO observation. Compare their spatial history effects.
adult <- pools %>% filter(stage=="adult")
print(adult)
stopifnot(all(adult$group==rep(c("aC","aK"),each=4)),
   identical(adult$sex[1:4],adult$sex[5:8]),identical(adult$batch[1:4],adult$batch[5:8]))
lab <- pool_differences(joint$lab$h)
pc <- history_change(joint$pc,"mean")
print(lab$paired)
print(rbind(Bap1=spatial_difference(lab$change)[1, ],TKO=spatial_difference(pc$h)[1, ]))

# 3. Repeat the shared weights under each read policy. A change
# of mode affects lab estimates only through the target weights.
# Keep the first comparison set available before testing differences
# between the PC and two H3K27ac definitions in 77d.
effects <- support <- weights <- records <- list()
for (mode in direct_modes) {
  assay <- eligible[eligible$mode==mode, ]
  test <- joint_responses(assay,sites,mode,"q20",draws,conditions)
  records[[mode]] <- test$records
  support[[mode]] <- test$support
  weights[[mode]] <- test$weights
  effects[[mode]] <- bind_rows(lapply(test$records,"[[","summary"))
}
initial <- bind_rows(effects)
print(filter(initial,mode=="r1",mark=="h",source %in% c("lab","pc_vs_mean")))
saveRDS(records,file.path(history_tables,"initial_resamples.rds"))
write_precise(initial,file.path(history_tables,"initial_effects.tsv"))
write_precise(bind_rows(support),file.path(history_tables,"history_primary_support.tsv"))
write_precise(bind_rows(weights),file.path(history_tables,"primary_weights.tsv.gz"))
cat(nrow(initial),"initial history comparisons under",history_tables,"\n")
