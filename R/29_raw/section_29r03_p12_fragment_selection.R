# 29_raw/section_29r03_p12_fragment_selection.R
# Can raw P12 fragments locate adult H3K27me3 gains without using plotted heights?
# Unit    an active summit assigned by P12 raw CPM or within-library ranks
# Inputs  29c11 counts and 29j01 joint class, calibration and adult signal
# Outputs 29_raw/tables/ early_fragment_check.tsv, per-rule assignments and training limits
# From research/R in mariner_env run
# Rscript 29_raw/section_29r03_p12_fragment_selection.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
source("29_polycomb/landmark_signals.R")
out <- raw_root
d <- joint_sites()
panel <- fragment_panel("early",d)
pairs <- list(all=1:4,batch1=1:2,batch2=3:4)
cohorts <- list(all=rep(TRUE,nrow(d)),holdout=d$held)
np <- reticulate::import("numpy",convert=FALSE)

# 29r03.1  Calculate one P12 difference two ways ----
# Average log2(CPM + 0.25) or the rank fraction. Rank tied counts
# at their average within the complete active summit panel.
selection_signals <- function(method) {
  v <- window_counts(panel,method,"local")
  list(CPM=historical_log(v$cpm+.25),rank=apply(v$raw,2L,rank,ties.method="average")/nrow(d))
}
signals <- selection_signals("map30")
print(signals$CPM[1:3,])
print(signals$rank[1:3,])

# 29r03.2  Estimate the high boundary in training chromosomes only ----
# The lower H3K36me2 group stays fixed at its original held-out
# definition. High P12 signal here means strictly above the upper
# training tertile, independent of the selected adult event type.
# Original adult summaries used a single-precision reduction. Keep
# the double-precision average beside it for inspection.
mean32 <- function(v) {
  total <- reticulate::py_to_r(np$sum(np$array(v,dtype="float32")))
  float32(as.numeric(total)/length(v))
}
stats <- assignments <- list()
for (method in modes) {
  measures <- selection_signals(method)
  for (definition in names(measures)) {
    x <- measures[[definition]]
    for (scope in names(pairs)) {
      ix <- pairs[[scope]]
      score <- ordered_mean(x[,4L+ix])-ordered_mean(x[,ix])
      cutoff <- quantile(score[!d$held],2/3,names=FALSE)
      above <- score>cutoff
      joint <- above & d$k36==1L
      id <- data.table(mode=method,definition,scope)
      assignments[[length(assignments)+1L]] <- cbind(id,data.table(landmark=d$landmark,score,cutoff,above,joint))
      for (pop in names(cohorts)) {
        i <- cohorts[[pop]]
        hi <- i & joint
        lo <- i & !joint
        result <- data.table(pop,rho=cor(score[i],d$e_me3_d[i],method="spearman"),
              adult_rho=cor(score[i],d$me3_d[i],method="spearman"),n_high=sum(hi),n_other=sum(lo),
              acquired_high=sum(d$relative_new[hi]),acquired_other=sum(d$relative_new[lo]),
              q10_high=sum(d$cross[hi]),q10_other=sum(d$cross[lo]),
              level_difference=float32(mean32(d$me3_d[hi])-mean32(d$me3_d[lo])),
              double_difference=mean(d$me3_d[hi])-mean(d$me3_d[lo]))
        stats[[length(stats)+1L]] <- cbind(id,result)
      }
    }
  }
}
groups <- rbindlist(assignments)
checks <- rbindlist(stats)
print(checks[mode=="map30"])
write_precise(checks[,!"double_difference"],file.path(out,"early_fragment_check.tsv"))
write_precise(checks[,.(mode,definition,scope,pop,level_difference,double_difference)],
              file.path(out,"early_fragment_precision.tsv"))
saveRDS(groups,file.path(out,"early_fragment_assignments.rds"))
cat("Saved P12 ranking and",nrow(checks),"signal comparisons under",out,"\n")
