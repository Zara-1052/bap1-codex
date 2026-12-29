# 84_spatial_recount/section_84h_held_dates.R
# Is the extra DNA change associated with U stable over choices of test date?
# Unit: two fitted response groups in a common date rotation and DNA fold.
# Inputs: 84g arm estimates.
# Outputs: 84_spatial_recount/tables/{refit_means,refit_differences,
#          holdout_by_rotation,rotation_ranges}.tsv
# Working directory: research/R
# Rscript 84_spatial_recount/section_84h_held_dates.R

suppressPackageStartupMessages(library(dplyr))
source("84_spatial_recount/recount_design.R")
fits <- read.delim(file.path(audit_tables,"refits.tsv.gz"))
comparisons <- list(c("U","neither"),c("both","A"),c("A","neither"),c("both","U"),c("A","U"))
measure <- c("core_adult","mid_adult","outer_adult","mid_ub","mid_ac")
fields <- setdiff(names(fits),c("variant","rot","split","fold","group"))
keys <- c("variant","rot","fold")

# 1. Keep the before-subtraction values. The absolute effective size
# and largest weight are properties of one arm. Differences in these
# columns below are retained to reproduce the old display only.
means <- fits %>% group_by(variant,group) %>% summarise(across(where(is.numeric),mean),.groups="drop")
print(select(filter(means,variant=="original"),group,n,ess,largest,all_of(measure)))
write_precise(means,file.path(audit_tables,"refit_means.tsv"))

# 2. Each rotation has exactly one selection split. The first review
# tried to group by split after removing it. Here use rotation to
# identify each pairing, and check its split before subtraction.
by_rotation <- distinct(fits,rot,split)
stopifnot(!anyDuplicated(by_rotation$rot),!anyDuplicated(fits[c(keys,"group")]))
pair_difference <- function(arms) {
  a <- fits %>% filter(group==arms[1]) %>% arrange(variant,rot,fold)
  b <- fits %>% filter(group==arms[2]) %>% arrange(variant,rot,fold)
  stopifnot(identical(a[c(keys,"split")],b[c(keys,"split")]))
  data.frame(a[keys],a[fields]-b[fields],contrast=paste(arms,collapse="_vs_"))
}
first <- pair_difference(comparisons[[1]])
print(head(select(filter(first,variant=="original"),rot,fold,all_of(measure))))
all <- bind_rows(lapply(comparisons,pair_difference))
average <- all %>% group_by(variant,contrast) %>% summarise(across(where(is.numeric),mean),.groups="drop")
print(average %>% filter(contrast %in% c("U_vs_neither","both_vs_A")) %>%
  select(variant,contrast,all_of(measure),mid_CAC,mid_k36me2))
write_precise(average,file.path(audit_tables,"refit_differences.tsv"))

# 3. Average the paired estimates across DNA folds before asking how
# often each sign appears. The rotations reuse dates. Their sign
# frequencies are a robustness check, not independent replicates.
held <- all %>% filter(variant=="original") %>% group_by(rot,contrast) %>%
   summarise(across(where(is.numeric),mean),.groups="drop")
ranges <- held %>% group_by(contrast) %>%
   summarise(across(all_of(measure),list(low=min,high=max,positive=~sum(.x>0))),.groups="drop")
print(as.data.frame(ranges))
write_precise(held,file.path(audit_tables,"holdout_by_rotation.tsv"))
write_precise(ranges,file.path(audit_tables,"rotation_ranges.tsv"))
cat(nrow(held),"test-date contrasts and",nrow(average),"model averages in",audit_tables,"\n")
