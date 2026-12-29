# 74_tet_reads/section_74d_balance_channels.R
# Does matching density and P7 state support the same regional signal?
# Unit: a strand observation in a shared baseline stratum.
# Inputs: 74b bin totals, 74c position contrasts and 72a chromosome draws.
# Outputs: 74_tet_reads/tables/{stratum_contrasts,channel_weights,
# effective_support,direct_contrasts}.tsv.gz
# Working directory: research/R
# Rscript 74_tet_reads/section_74d_balance_channels.R

suppressPackageStartupMessages(library(dplyr))
source("74_tet_reads/matched_strata.R")
source("shared/precision.R")
data.table::setDTthreads(1L)
bins <- direct_sums("bins")
draws <- rbind(observed=rep(1,19L),pc_draws())
comparisons <- comparison_groups()
matches <- c("none","density","p7")

# 1. Identify the P7 and density bins observed in all six channels
# at late-site centers. Compare these R1 events with the much
# smaller set of identical R1 dyads in 74c.
late <- filter(bins,mode=="r1",group=="pc_late",window=="core")
strata <- stratum_channels(late)
balanced <- match_strata(strata,"p7")
print(head(filter(balanced$bins,common),4))
print(balanced$meta)
print(balanced$effective)
print(direct_interval(stratum_effect(balanced,draws)))

# 2. An unmatched comparison still requires an opposite-strand P7
# measurement. Compare balancing on density alone and on all 64
# strata. Each estimate has a counterpart subtracting the sampled
# P7 signal before calculating the TKO minus WT change.
effects <- support <- weights <- list()
for (policy in direct_modes) {
  one <- bins[bins$mode==policy, ]
  panels <- split(one,list(one$group,one$window),drop=TRUE)
  for (method in matches) {
    score <- matched_profiles(panels,method,draws,comparisons)
    key <- paste(policy,method)
    effects[[key]] <- data.frame(mode=policy,kind="stratum",score$effects)
    support[[key]] <- data.frame(mode=policy,score$support)
    weights[[key]] <- data.frame(mode=policy,score$weights)
  }
  cat(policy,length(panels),"group windows\n")
}
stratified <- bind_rows(effects)
counts <- bind_rows(support)
print(filter(stratified,mode=="r1",group=="pc_late",window=="coreMinusFlank",
             mark=="h",contrast=="vs_mean",subtract=="none"))
print(filter(counts,retained_bins==1L,computed<n) %>% head())
write_precise(stratified,file.path(direct_tables,"stratum_contrasts.tsv.gz"))
write_precise(counts,file.path(direct_tables,"effective_support.tsv.gz"))
write_precise(bind_rows(weights),file.path(direct_tables,"channel_weights.tsv.gz"))

# 3. Combine with the exact-position comparisons. The meaning of
# n changes with kind. The two forms of support must stay distinct.
position <- data.table::fread(file.path(direct_tables,"position_contrasts.tsv.gz"),
             data.table=FALSE,na.strings="NA")
all_effects <- bind_rows(position,stratified) %>%
  arrange(mode,kind,support,group,subtract,window,contrast,mark)
write_precise(all_effects,file.path(direct_tables,"direct_contrasts.tsv.gz"))
cat(nrow(all_effects),"raw contrasts in",direct_tables,"\n")
