# 29_reference/section_29f07_normal_at_gains.R
# Was the adult H3K27me3 response largest where this mark normally declines?
# Unit    one active H2AK119ub-gaining summit previously outside the control H3K27me3 consensus
# Inputs  29d1 matched site population and the 29f04 rank and input-normalized profiles
# Outputs 29_reference/tables/ normal_H3K27me3 effects, quartiles, site traces and ranks by study partition
# From research/R in mariner_env run
# Rscript 29_reference/section_29f07_normal_at_gains.R

library(data.table)
setDTthreads(1L)
source("29_reference/reference_alignment.R")
out <- public_root
reference <- readRDS(file.path(out,"external_me3.rds"))
sites <- readRDS(file.path(prediction_root,"matched_sites.rds"))
features <- c("P7_range","P12_range","P21_range","P21mP7_range","P21mP12_range","P12mP7_range",
    "P21mP7_range_pair","P21mP12_range_pair","P21mP7_L","P21mP12_L","P21mP7_IP_range","P21mP12_IP_range",
    "P21mP7_flank","e_me3_d","e_me3_c","k36me2_d","k36me3_d")
targets <- c("me3_d","me3_m","me3_c","focal_d","ub_d","ac_d","k36me2_d","rna_cov_change")
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29f07.1  Keep each age visible before forming a difference ----
# A negative P21mP7_range is a lower percentile in P21 than P7,
# relative to windows on the same chromosome in each individual IP.
# The adult laboratory change is measured on separate tracks.
all_sites <- add_public_me3(sites,reference)
saveRDS(all_sites,file.path(out,"normal_gain_sites.rds"))
print(head(all_sites[,.(landmark,P7_range,P21_range,P21mP7_range,me3_d)]))
print(rank_interval(all_sites$P21mP7_range,all_sites$me3_d,all_sites$chrom))

# 29f07.2  Delete one chromosome before recalculating ranks ----
# Each feature has its own available-case set. A non-finite target
# would remain missing for that contrast, as in the original rank test.
compare_feature <- function(name,population) {
  d <- population[is.finite(population[[name]])]
  response <- setdiff(targets,name)
  ranks <- rbindlist(lapply(response,function(target) {
    cbind(data.table(raw_feature=name,target),rank_interval(d[[name]],d[[target]],d$chrom))
  }))
  if (uniqueN(d[[name]])<10L) return(list(ranks=ranks))
  breaks <- quantile(d[[name]],0:4/4,names=FALSE,type=7)
  stopifnot(!anyDuplicated(breaks))
  group <- cut(d[[name]],breaks,right=TRUE,include.lowest=TRUE,labels=FALSE)
  # Retain all values equal to the upper edge in the lower interval.
  classes <- data.table(landmark=d$landmark,feature=name,group)
  d[,value:=d[[name]]]
  results <- d[,.(feature=name,n=.N,mean=mean(value),median=median(value),effect=mean(me3_d),
    low_positive=sum(me3_d>0),over1=sum(me3_d>1),under_minus1=sum(me3_d< -1),positive_call=sum(me3_gain)),by=group]
  list(ranks=ranks,classes=classes,results=results)
}
for (scope in c("training","holdout","all")) {
  d <- all_sites[chrom %in% chromosome_set(scope)]
  pieces <- parallel::mclapply(features,compare_feature,population=d,mc.cores=workers,mc.preschedule=FALSE)
  bad <- which(!vapply(pieces,is.list,TRUE))
  if (length(bad)) stop(features[bad[1]]," ",pieces[[bad[1]]])
  ranks <- rbindlist(lapply(pieces,"[[","ranks"))
  bins <- rbindlist(lapply(pieces,"[[","results"))
  classes <- rbindlist(lapply(pieces,"[[","classes"))
  fields <- c("landmark","chrom","center","me3_d","focal_d","e_me3_d","k36me2_d","ac_d","ub_d",
              grep("^P(7|12|21)",names(d),value=TRUE))
  print(ranks[target=="me3_d"])
  write_precise(ranks,file.path(out,paste0("normal_H3K27me3_",scope,".tsv")))
  write_precise(bins,file.path(out,paste0("normal_H3K27me3_groups_",scope,".tsv")))
  write_precise(classes,file.path(out,paste0("normal_assignments_",scope,".tsv.gz")))
  write_precise(d[,..fields],file.path(out,paste0("normal_H3K27me3_sites_",scope,".tsv.gz")))
}
cat("Saved normal trajectories and active-site rank tests in",out,"\n")
