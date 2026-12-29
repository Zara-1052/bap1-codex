# 29_joint/section_29j05_membership_sensitivity.R
# Does percent conversion matter when a third of the training panel falls exactly on a measured value?
# Unit    an included site or a matched comparison under the original and direct-probability cutoffs
# Inputs  29j01–04 run with BAP1_TERTILE_INPUT=percent and separately with direct
# Outputs 29_joint/tables/ threshold memberships, frequency differences and changed estimates
# From research/R in mariner_env run
# Rscript 29_joint/section_29j05_membership_sensitivity.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "29_joint/tables"
direct <- file.path(out,"direct_probabilities")

# 29j05.1  Preserve the exact boundary value and neighboring observations ----
# In R, 1 + (3907-1)*2/3 equals rank 2605. The historical percentile
# interface first converts the fraction to a percent and back. The
# floating-point result falls just below that same observed value.
assignments <- function(file) {
  original <- readRDS(file.path(out,file))
  alternative <- readRDS(file.path(direct,file))
  stopifnot(identical(original$landmark,alternative$landmark))
  rows <- original$early!=alternative$early | original$k36!=alternative$k36
  data.table(landmark=original$landmark[rows],chrom=original$chrom[rows],held=original$held[rows],
      early_signal=original$e_me3_d[rows],k36_signal=original$k36me2_d[rows],
      early=original$early[rows],k36=original$k36[rows],
      early_direct=alternative$early[rows],k36_direct=alternative$k36[rows])
}
changed <- rbindlist(list(matched=assignments("matched_relative.rds"),broad=assignments("broad_relative.rds")),idcol="panel")
changed[,joint_changed:=(early==3L & k36==1L)!=(early_direct==3L & k36_direct==1L)]
print(changed,digits=17)
write_precise(changed,file.path(out,"changed_classification.tsv"))

# 29j05.2  Propagate the change through matched comparisons ----
# Keep the combined, single-axis and held-out contrasts separate.
results <- counts <- list()
for (scope in c("training","holdout","all")) {
  label <- paste0("matched_",scope,".rds")
  first <- readRDS(file.path(out,label))
  alternate <- readRDS(file.path(direct,label))
  contrasts <- merge(first$ratio,alternate$ratio,by=c("test","mode","window"),
                     all=TRUE,suffixes=c("_source","_direct"))
  contrasts[,c("change","direction","interval"):=list(ratioD_direct-ratioD_source,
      sign(ratioD_source)!=sign(ratioD_direct),sign(ratio_low_source)!=sign(ratio_low_direct) |
      sign(ratio_high_source)!=sign(ratio_high_direct))]
  results[[scope]] <- contrasts
  file <- paste0("joint_groups_",scope,".tsv")
  a <- fread(file.path(out,file))
  b <- fread(file.path(direct,file))
  stopifnot(identical(a$group,b$group))
  counts[[scope]] <- data.table(group=a$group,change_n=b$n-a$n,
      change_new=b$consensus_new-a$consensus_new,change_above_p10=b$cross-a$cross,
      change_above_one=b$GT1-a$GT1,change_mean=b$avg-a$avg)
}
comparison <- rbindlist(results,idcol="scope")
size <- rbindlist(counts,idcol="scope")
print(size[change_n!=0L])
print(comparison[,.(changed=sum(change!=0),max_abs=max(abs(change)),flips=sum(direction),
        interval_changes=sum(interval)),by=scope])
write_precise(comparison,file.path(out,"threshold_estimates.tsv"))
write_precise(size,file.path(out,"threshold_groups.tsv"))
cat("Saved threshold sensitivity in",out,"\n")
