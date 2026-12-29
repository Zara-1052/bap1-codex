# 87_activity_history/section_87t15_uniform_background.R
# Could uniform background by itself account for the apparent age difference?
# Unit: one possible fraction of autosomal reads attributed to background, across libraries.
# Inputs: 04a masked genome lengths, 87t04 core and flank counts, 87t13 variance formula.
# Outputs: tables/territory_density.tsv, kappa_background_sweep.tsv, full_length_sweep.tsv,
#          background_limits.tsv, background_comparison.tsv and flank_density.tsv.
# Working directory: research/R
# Rscript 87_activity_history/section_87t15_uniform_background.R

suppressPackageStartupMessages(library(dplyr))
source("87_activity_history/history_counts.R")
source("87_activity_history/loss_inference.R")
samples <- read.delim(file.path(history_tables,"ac_samples.tsv"))
sequence <- read.delim("04_reference/tables/sequence.tsv")
auto <- filter(sequence,chrom %in% paste0("chr",1:19))
stopifnot(nrow(auto)==19,!anyDuplicated(auto$chrom))
readable <- sum(auto$length-auto$N_historical)
full <- sum(auto$length)
windows <- load_history("frank_windows")
late <- with(windows$positions,clean & distal & ac_class=="Late")
early <- with(windows$positions,clean & distal & ac_class=="Early")
late_core <- colMeans(windows$core[late,])
early_core <- colMeans(windows$core[early,])
far <- windows$far*1001/16000

# 1. If every unique fragment fell uniformly on readable autosomes,
# a core would receive N × 1001 / G. A uniform component cannot
# exceed the lowest observed density in any of the four territories.
uniform <- samples$total_unique*1001/readable
territory <- data.frame(samples[c("sample","stage","gt")],core_early=early_core/uniform,
           core_late=late_core/uniform,far_early=colMeans(far[early,])/uniform,
           far_late=colMeans(far[late,])/uniform)
density <- as.matrix(territory[,4:7])
cap <- apply(density,1,min)
where <- colnames(density)[max.col(-density,ties.method="first")]
limits <- data.frame(sample=samples$sample,cap,where)
print(limits[order(cap),])
flanks <- colMeans(far[early | late,])
flank_density <- data.frame(sample=samples$sample,relative_to_readable=flanks/uniform,
                            relative_to_full=flanks/(samples$total_unique*1001/full))

# 2. Search the entire original grid, including values beyond the
# feasible range. Stop a contrast when either group has a nonpositive
# mean for any single library. Subtract from group means, without clipping.
uniform_sweep <- function(bp,step) {
  bind_rows(lapply(round(seq(0,1,by=step),3),function(lam) {
    amount <- lam*samples$total_unique*1001/bp
    le <- late_core-amount
    ee <- early_core-amount
    if (any(le<=0 | ee<=0)) return(data.frame(lam,valid=FALSE,early_mean_min=min(ee)))
    effect <- loss_difference(log2(le/ee),samples)
    data.frame(lam,valid=TRUE,bg_per_site_median=median(amount),early_mean_min=min(ee),
         kappa_P12=effect$kappa_P12,kappa_adult=effect$kappa_adult,diff=effect$kappa_diff,
         diff_se=effect$diff_se,t_lo=effect$t_lo,t_hi=effect$t_hi,
         eff_P12=effect$eff_P12,eff_adult=effect$eff_adult)
  }))
}
sweep <- uniform_sweep(readable,.025)
feasible <- filter(sweep,valid,lam<=min(cap))
print(tail(feasible,1))
cat("Age difference over the feasible grid",range(feasible$diff),"\n")

# 3. Historical diagnostic only. Counting all autosomal bases as
# readable spread a fixed background over too much sequence. Show
# the impact at the shared grid points and the lost comparisons.
historical <- uniform_sweep(full,.05) %>% select(-t_lo,-t_hi)
comparison <- inner_join(historical,sweep,by="lam",suffix=c("_full","_readable")) %>%
  mutate(change=diff_readable-diff_full,feasible=lam<=min(cap))
cat(full,"total bp and",readable,"readable bp. Nonpositive after correction",
    sum(comparison$valid_full & !comparison$valid_readable),"of",nrow(comparison),"shared fractions\n")
write_precise(territory,file.path(history_tables,"territory_density.tsv"))
write_precise(limits,file.path(history_tables,"background_limits.tsv"))
write_precise(sweep,file.path(history_tables,"kappa_background_sweep.tsv"))
write_precise(historical,file.path(history_tables,"full_length_sweep.tsv"))
write_precise(comparison,file.path(history_tables,"background_comparison.tsv"))
write_precise(flank_density,file.path(history_tables,"flank_density.tsv"))
cat("Saved territory and fraction grids in",history_tables,"\n")
