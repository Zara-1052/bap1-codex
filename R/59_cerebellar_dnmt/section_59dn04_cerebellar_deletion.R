# 59_cerebellar_dnmt/section_59dn04_cerebellar_deletion.R
# Is the reduction in modified CG concentrated at sites of normal gain?
# Unit: a library or an equal-weighted genotype contrast over four control screens.
# Inputs: 59dn03 current and initial effects with their chromosome omissions.
# Outputs: 59_cerebellar_dnmt/tables/effects.tsv.gz, splits.tsv.gz, all_omissions.rds,
# displaced_adjustment.tsv.gz and historical/effects.tsv.gz.
# Working directory: research/R
# Rscript 59_cerebellar_dnmt/section_59dn04_cerebellar_deletion.R

suppressPackageStartupMessages(library(dplyr))
source("59_cerebellar_dnmt/sparse_comparisons.R")
history <- "59_cerebellar_dnmt/historical"
current <- readRDS(file.path(dnmt_tables,"sparse_effects.rds"))
initial <- readRDS(file.path(history,"first_effects.rds"))

# 1. Look at totals for the first control. Average equally over
# the four full estimates, then drop a chromosome across all screens.
one <- with(current$labels,which(mode=="observed" & group=="gain" & sample=="flox1"))
totals <- do.call(cbind,lapply(current$values[one],"[[","T"))
colnames(totals) <- current$labels$screen[one]
print(head(totals))
print(dnmt_summary(totals))

# 2. Fit an equal-weighted contrast, then compare gains against
# stable regions. A site-weighted and a window-weighted estimate
# differ when windows contribute different numbers of measured CpGs.
library_effects <- four_screens(current)
genotypes <- equal_libraries(library_effects)
combined <- region_differences(genotypes)
effects <- sparse_intervals(combined)
print(effects$summary %>% filter(sample=="difference",mode=="observed",
          group %in% c("gain","stable","gain_minus_stable","gain_KR","gain_Aclow","gain_neither_noac")) %>%
          select(group,metric,value,lo,hi))
print(effects$summary %>% filter(group=="gain",sample=="difference",
            metric %in% c("A","A_centered","A_net","A21_centered")) %>% select(mode,metric,value,lo,hi))
write_precise(effects$summary,file.path(dnmt_tables,"effects.tsv.gz"))
write_precise(effects$splits,file.path(dnmt_tables,"splits.tsv.gz"))
saveRDS(combined,file.path(dnmt_tables,"all_omissions.rds"))

# 3. After observing a positive shifted effect, the original analysis
# also estimated the placement contribution for that score. Rebuild
# the earlier set without those terms. Inspect all additions directly.
earlier <- four_screens(initial)
old_effects <- region_differences(equal_libraries(earlier))
previous <- sparse_intervals(old_effects)$summary
additional <- anti_join(effects$summary,previous,by=dnmt_keys)
common <- inner_join(previous,effects$summary,by=dnmt_keys,relationship="one-to-one",suffix=c("_old","_new"))
stopifnot(nrow(common)==nrow(previous),all(startsWith(additional$metric,"A21_")))
for (term in setdiff(names(previous),dnmt_keys))
  stopifnot(all(common[[paste0(term,"_old")]]==common[[paste0(term,"_new")]]))
write_precise(previous,file.path(history,"effects.tsv.gz"))
write_precise(additional,file.path(dnmt_tables,"displaced_adjustment.tsv.gz"))
cat(nrow(previous),"earlier results and",nrow(additional),"added shifted controls in",dnmt_tables,"\n")
