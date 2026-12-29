# 24_consumers/section_24ak_ub_selection.R
# How many regulatory windows cross a gain threshold after rescaling?
# Unit is a 500 bp trajectory window with a 1 kb chromatin measurement.
# Inputs are the 45ae panel, 45aa per-library covariates, 55 upward
# H2AK119ub weights and the two 24ac totals. Outputs are tables/q5_*,
# v5_q5_membership.tsv and v5_q5_weighted.tsv.
# Working directory is research/R
# Rscript 24_consumers/section_24ak_ub_selection.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "24_consumers/tables"
acquisition <- "45_acquisition/tables"
covariates <- "45_acquisition/covariates"
weights_path <- "55_regulatory/tables/upward_ub_weights.tsv.gz"
splits <- c("11","12","21","22")
fields <- c("chrom","start","ub_gain","ub_loss","flag_k4","flag_ring","flag_ac_loss","ub_d",
            "lab_adult_ub_near_d",paste0("gain",splits),paste0("total_adult",splits))
panel <- as.data.table(readRDS(file.path(acquisition,"full_panel.rds"))[fields])
samples <- fread(file.path(acquisition,"covariate_sources.tsv"))[stage=="adult" & mark=="ub"]
totals <- fread(file.path(out,"track_totals.tsv"))
direct <- fread(file.path(out,"v1_totals.tsv"))
stopifnot(nrow(samples)==12L,all(table(samples$condition)==6L),!anyDuplicated(panel,by=c("chrom","start")))

# 24ak.1  Apply each library's factor before adding the pseudocount ----
# The input is a regional mean score. The original selection threshold
# acts on the difference of the two groups' mean log2(score + 1).
near <- vapply(samples$track,function(track)
  readRDS(file.path(covariates,paste0(track,".rds")))[,"near"],numeric(nrow(panel)))
ub_change <- function(factors) {
  transformed <- log2(sweep(near,2L,factors,"*")+1)
  rowMeans(transformed[,samples$condition=="mut"])-rowMeans(transformed[,samples$condition=="ctrl"])
}
equal_totals <- function(source) {
  amounts <- source$autosomal_total[match(samples$track,source$track)]
  stopifnot(all(amounts>0))
  exp(mean(log(amounts)))/amounts
}
lab <- ub_change(rep(1,nrow(samples)))
scaled <- ub_change(equal_totals(totals))
native <- ub_change(equal_totals(direct))
print(data.table(track=samples$track,log2_factor=log2(equal_totals(totals))))
cat("Maximum absolute discrepancy from 45ae",max(abs(lab-panel$ub_d)),
    "mean before and after",mean(lab),mean(scaled),"\n")
stopifnot(all(abs(lab-panel$ub_d)<1e-5),all(abs(lab-panel$lab_adult_ub_near_d)<1e-5),
          all((lab>=.10)==(panel$ub_d>=.10)),all((lab>=.25)==(panel$ub_d>=.25)))

# 24ak.2  Keep the candidate window set fixed before applying the threshold ----
# KR requires both higher H3K4me3 and higher RING1B. Ac requires lower
# H3K27ac. A window satisfying both definitions belongs to neither arm.
both <- panel$flag_k4 & panel$flag_ring
arms <- list(KR=both & !panel$flag_ac_loss,Ac=panel$flag_ac_loss & !both)
peak <- panel$ub_gain & !panel$ub_loss
stopifnot(!any(arms$KR & arms$Ac))
summary <- changes <- membership <- list()
for (split in splits) {
  normal <- panel[[paste0("gain",split)]] %in% TRUE
  eligible <- normal & peak
  outcome <- panel[[paste0("total_adult",split)]]
  for (threshold in c(.10,.25)) {
    initial <- eligible & lab>=threshold
    for (scale in c("lab","depth")) {
      d <- if (scale=="lab") lab else scaled
      use <- eligible & d>=threshold
      kr <- use & arms$KR
      ac <- use & arms$Ac
      mean_kr <- mean(outcome[kr],na.rm=TRUE)
      mean_ac <- mean(outcome[ac],na.rm=TRUE)
      summary[[paste(split,threshold,scale)]] <- data.table(split=split,scale=scale,
          threshold=threshold,n_peak_windows=sum(eligible),n_KR=sum(kr),mean_ub_d_KR=mean(d[kr]),
          unweighted_total_adult_KR=mean_kr,n_Ac=sum(ac),mean_ub_d_Ac=mean(d[ac]),
          unweighted_total_adult_Ac=mean_ac,unweighted_KR_minus_Ac=mean_kr-mean_ac,
          n_added_vs_lab=sum(use & !initial & (arms$KR | arms$Ac)),
          n_removed_vs_lab=sum(initial & !use & (arms$KR | arms$Ac)))
    }
    # Retain every candidate so that a window failing either threshold
    # can be identified without inferring membership from a count.
    i <- which(eligible)
    membership[[paste(split,threshold)]] <- data.table(split=split,threshold=threshold,
        site=i-1L,chrom=panel$chrom[i],start=panel$start[i],
        KR=arms$KR[i],Ac=arms$Ac[i],lab=lab[i],depth=scaled[i],native=native[i],
        keep_lab=lab[i]>=threshold,keep_depth=scaled[i]>=threshold,keep_native=native[i]>=threshold,
        T=outcome[i])
  }
  for (arm in names(arms)) {
    initial <- eligible & arms[[arm]] & lab>=.1
    updated <- eligible & arms[[arm]] & native>=.1
    added <- updated & !initial
    changes[[paste(split,arm)]] <- data.table(split=split,group=arm,n_lab=sum(initial),
       n_depth=sum(updated),n_added=sum(added),n_removed=sum(initial & !updated),
       mean_T_lab=mean(outcome[initial],na.rm=TRUE),mean_T_added=mean(outcome[added],na.rm=TRUE),
       mean_T_depth=mean(outcome[updated],na.rm=TRUE),
       lab_ub_d_of_added_min=min(lab[added]),lab_ub_d_of_added_max=max(lab[added]))
  }
}
write_precise(rbindlist(summary),file.path(out,"q5_geography_ub.tsv"))
write_precise(rbindlist(changes),file.path(out,"v5_q5_membership.tsv"))
write_precise(rbindlist(membership),file.path(out,"q5_candidates.tsv.gz"))
print(rbindlist(changes))

# 24ak.3  Isolate the level change at the original fitted weights ----
# These weights apply to the original selected windows. Newly admitted
# windows have no fitted weight in this comparison.
weights <- fread(weights_path)[scope=="rise" & model=="Ub"]
indices <- weights$site+1L
stopifnot(all(panel$chrom[indices]==weights$chrom),all(panel$start[indices]==weights$start),
          all(abs(weights$ub_d-panel$ub_d[indices])<1e-5))
weights[,ub_d_depth:=native[indices]]
weighted <- weights[,{
  w <- weight/sum(weight)
  .(n=.N,T=sum(w*T),ub_d_lab=sum(w*ub_d),ub_d_depth_same_weights=sum(w*ub_d_depth))
},by=.(early,adult,test_sex,arm)]
print(weighted[,.(T=mean(T),lab=mean(ub_d_lab),depth=mean(ub_d_depth_same_weights)),by=arm])
write_precise(weighted,file.path(out,"v5_q5_weighted.tsv"))
cat("Saved window identities and fixed-weight estimates in",out,"\n")

