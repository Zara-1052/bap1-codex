# 29_contacts/section_29z16_early_antibodies.R
# Which Zic-area findings depend on the unresolved identities of two early H2A.Z tracks?
# Unit    a local mark in a tile, named interval or paired comparison
# Inputs  29z12–15 signals, 02d label alternatives and 29b4–5 recalibrated windows
# Outputs 29_contacts/tables/ zic_early_profiles.rds, zic_early_effects.tsv and zic_early_changes.tsv
# Working directory research/R
# Rscript 29_contacts/section_29z16_early_antibodies.R

library(data.table)
setDTthreads(1L)
source("29_contacts/zic_comparisons.R")
source("29_polycomb/early_signal_sets.R")
observed <- readRDS(file.path(zic_root,"zic_tracks.rds"))
profiles <- readRDS(file.path(zic_root,"zic_profiles.rds"))
alternate <- readRDS(file.path(zic_root,"zic_recalibrated.rds"))
summits <- readRDS(file.path(zic_root,"zic_summit_libraries.rds"))
query <- readRDS(file.path(identity_dir,"query_keys.rds"))
variants <- c("recorded",early_versions)

# 29z16.1  Inspect the original two libraries and their alternate panel membership ----
# The exchange moves mutant 3 in H2A.Zac and mutant 2 in H2A.Zub.
# Excluding those libraries leaves four controls and three mutants.
# Adult H2A.Z and the P12 H3K27me3 used in the joint rule stay fixed.
print(assignments[exchange!=recorded])
heights <- cbind(observed[,..early_keys],alternate)
local <- identity_comparison(heights,profiles,"Zic")
saveRDS(c(list(coordinates=observed[,.(region,start,end)],recorded=assigned_means(heights,"recorded")),
          local$options),file.path(zic_root,"zic_early_profiles.rds"))
write_precise(local$changes,file.path(zic_root,"zic_early_profile_changes.tsv"))

# 29z16.2  Match the 16 summit windows independently of the tiles ----
# The repeated scale changes control heights as well as mutant heights.
# Use the same upstream matrix as the genome-wide antibody analysis.
eligible <- which(query$panel=="ub_local")
i <- eligible[match(summits$row,query$row[eligible])]
stopifnot(all(summits$start==query$start[i]),all(summits$end==query$end[i]))
peak_heights <- copy(summits[,..early_keys])
for (track in unique(changed_ids$track)) {
  values <- readRDS(file.path(identity_dir,paste0("windows_",track,".rds")))[i,,drop=FALSE]
  stopifnot(all(peak_heights[[track]]==values[,"recorded"]))
  for (version in setdiff(colnames(values),"recorded"))
    peak_heights[,(paste0(version,"_",track)):=values[,version]]
}
choose_heights <- function(d,version) {
  x <- copy(d[,..early_keys])
  if (endsWith(version,"_rescaled")) {
    label <- sub("_rescaled$","",version)
    for (track in changed_ids[version==label,track]) x[,(track):=d[[paste0(label,"_",track)]]]
  }
  x
}

# 29z16.3  Repeat individual and within-library contrasts ----
# Welch denominators use each group's own degrees of freedom after
# exclusion. The four library assignments are competing sensitivities.
test_zic <- function(values,region,pairs,kind,version,antibody) {
  label <- sub("_rescaled$","",version)
  group <- assignments[which(assignments[[label]]==antibody),.(track,condition,block="all")]
  x <- choose_heights(values,version)
  x[,region:=region]
  single <- kind=="summit"
  signals <- library_log(as.matrix(x[,group$track,with=FALSE]),single)
  results <- lapply(seq_len(nrow(x)),function(j) {
    fit <- group_change(signals[j,],group$condition,group$block,single)
    data.table(left=region[j],right="individual",scale="log1p",n=nrow(group),
               ctrl=fit$ctrl,mut=fit$mut,effect=fit$effect,low=fit$low,high=fit$high,se=fit$se,df=fit$df)
  })
  for (j in seq_len(nrow(pairs))) {
    item <- pairs[j]
    two <- x[match(c(item$left,item$right),region)]
    stopifnot(!anyNA(two$region))
    results[[length(results)+1L]] <- cbind(item,mark_pair(two,group,allow_ratio=single))
  }
  cbind(version=version,kind=kind,mark=antibody,rbindlist(results))
}
included <- observed$region!="tile"
effects <- list()
for (option in variants) for (mark in c("zac","zub")) {
  effects[[paste(option,mark,"summit")]] <- test_zic(peak_heights,summits$region,
                       summit_comparisons,"summit",option,mark)
  effects[[paste(option,mark,"named")]] <- test_zic(heights[included],observed$region[included],
                       region_comparisons,"named",option,mark)
}
all_estimates <- rbindlist(effects)
keys <- c("kind","mark","left","right","scale")
recorded <- all_estimates[version=="recorded",c(keys,"effect","low","high"),with=FALSE]
setnames(recorded,c("effect","low","high"),c("recorded","low_recorded","high_recorded"))
contrast <- merge(all_estimates[version!="recorded"],recorded,by=keys,all.x=TRUE)
stopifnot(!anyNA(contrast$recorded))
contrast[,effect_change:=effect-recorded]
contrast[,sign_change:=sign(recorded)!=sign(effect)]
contrast[,lost_interval:=is.na(low) & !is.na(low_recorded)]
contrast[,restored_interval:=!is.na(low) & is.na(low_recorded)]
contrast[,interval_change:=(low>0)!=(low_recorded>0) | (high<0)!=(high_recorded<0)]
print(contrast[lost_interval | restored_interval,.(version,kind,mark,left,right,scale,effect,se,df)])
changes <- contrast[,.(records=.N,reversals=sum(sign_change),changed_intervals=sum(interval_change,na.rm=TRUE),
                 lost=sum(lost_interval),restored=sum(restored_interval),max_difference=max(abs(effect_change))),by=.(version,kind,mark,scale)]
print(changes[scale=="log1p"])
print(contrast[left=="ub_295" & right=="ub_223" & scale=="log1p",.(mark,version,recorded,effect,low,high)])
write_precise(all_estimates,file.path(zic_root,"zic_early_effects.tsv"))
write_precise(contrast,file.path(zic_root,"zic_early_differences.tsv"))
write_precise(changes,file.path(zic_root,"zic_early_changes.tsv"))
cat("Saved all early label sensitivities in",zic_root,"\n")
