# 46_ring_dna/section_46n_activity_strata.R
# Among H2AK119ub gains, does the DNA effect depend on activity and RING1B?
# Unit: summit group, activity or writer contrast in a lab pool.
# Inputs: 46h paired measurements, 46k site properties and 01a pool IDs.
# Outputs: 46_ring_dna/tables/activity_{contrasts,profiles,risks}.tsv.gz
# and the population row indices in activity_members.rds.
# Working directory: research/R
# Rscript 46_ring_dna/section_46n_activity_strata.R

suppressPackageStartupMessages(library(dplyr))
source("46_ring_dna/summit_dna.R")
source("46_ring_dna/pool_effects.R")
source("46_ring_dna/activity_groups.R")
source("shared/precision.R")
tables <- "46_ring_dna/tables"
sites <- readRDS(file.path(tables,"properties.rds"))
lab <- readRDS(file.path(tables,"joint.rds"))$lab
pools <- dna_pools()
data.table::setDTthreads(1L)
features <- c("ub_Fold","ring_Fold","q30_near_primary_d","q30_near_earlier_batch_d",
 "unique_near_primary_d","unique_near_earlier_batch_d","near_adult_ring_c","near_adult_ring_d",
 "near_adult_ub_c","near_adult_ub_d","near_adult_ac_c","near_adult_ac_d","near_adult_me3_c",
 "near_adult_me3_d","near_adult_atac_c","near_adult_atac_d","near_adult_k36me2_c","near_adult_k36me2_d",
 "near_adult_z_c","near_adult_z_d","near_P12_ub_c","near_P12_ub_d","near_P12_me3_c","near_P12_me3_d",
 "near_P12_ac_c","near_P12_ac_d","near_adult_gst_d","pc_adult_c","pc_adult_d","distance_island","cpg","gc",
 "tss_dist","gains_10000","gains_50000","visible_500","ctrl_ac","ctrl_me3","young_ac","young_me3",
 "Gu_core_WT","Gu_core_a1","Gu_core_a2","Gu_core_dN","Gu_core_delta_lab")

# 1. Choose the center assay first, then the testing status for RING1B.
# A second comparison within these groups separates active and other sites.
sets <- activity_populations(sites)
tests <- activity_contrasts(sets)
saveRDS(sets,file.path(tables,"activity_members.rds"))
active <- sets[["ub gain all control_ac"]]$i
other <- sets[["ub gain all no_control_ac"]]$i
cat(length(active),"active dual gains and",length(other),"others selected from H2AK119ub\n")
print(head(sites[active,c("chrom","center","ctrl_ac","ring_Fold","ub_Fold","core_adult_total_all_d")]))

# 2. Use individual central DNA responses to measure direction. For
# events in both batches require the same direction past the cutoff in each.
zones <- list(core=lab[,"core", ],near=lab[,"near", ],flank=lab[,"flank", ],
              spatial=lab[,"core", ]-lab[,"flank", ])
events <- list()
for (mark in dna_marks) {
  x <- zones$core[,paste0(pools$sample_id,"_",mark)]
  delta <- x[,13:16]-x[,9:12]
  b1 <- rowMeans(delta[,c(1,3)])
  b2 <- rowMeans(delta[,c(2,4)])
  for (label in c("up","down")) {
    direction <- if (label=="up") 1 else -1
    key <- paste(mark,label,sep="_")
    events[[key]] <- rowMeans(delta)*direction>1e-6
    for (cut in c(0,2,5,10))
      events[[paste0(key,"_both",cut)]] <- b1*direction>cut+1e-6 & b2*direction>cut+1e-6
  }
}
event_matrix <- 1L*as.matrix(as.data.frame(events))
ids <- data.frame(region=rep(names(zones),each=3),mark=dna_marks)
individual <- do.call(cbind,unname(lapply(zones,function(x)
  vapply(dna_marks,function(mark) {
    v <- x[,paste0(pools$sample_id,"_",mark)]
    rowMeans(v[,13:16])-rowMeans(v[,9:12])
  },numeric(nrow(x))))))
colnames(individual) <- paste(ids$region,ids$mark)
profile <- function(i) {
  bind_rows(lapply(features,function(field) {
    values <- as.numeric(na.omit(sites[[field]][i]))
    q <- quantile(values,c(.1,.5,.9),names=FALSE)
    data.frame(feature=field,n_est=length(values),mean=mean(values),median=q[2],q10=q[1],q90=q[3])
  }))
}

# 3. Retain the group means, chromosome omissions and event rates. Each
# omission removes the same chromosome in the two arms of a comparison.
populations <- profiles <- risks <- labels <- means <- list()
for (name in names(sets)) {
  i <- sets[[name]]$i
  key <- data.frame(sets[[name]]$key,n=length(i),n_chr=n_distinct(sites$chrom[i]),
     centers=sum(sites$N_core[i]),category="group",ring_ref="",activity_ref="",n_ref=0L)
  v <- do.call(rbind,lapply(zones,function(x) pool_matrix(colMeans(x[i,,drop=FALSE]),pools)))
  jk <- omit_chromosome(sites$chrom[i],individual[i,,drop=FALSE])
  counts <- event_matrix[i,,drop=FALSE]
  fractions <- omit_chromosome(sites$chrom[i],counts)
  populations[[name]] <- list(key=key,pools=v,jack=jk,events=fractions)
  interval <- genomic_interval(fractions)
  risks[[name]] <- data.frame(key,event=interval$measure,n_event=colSums(counts),
               fraction=interval$value,lo=interval$lo,hi=interval$hi,row.names=NULL)
  if (key$sensitivity=="all") profiles[[name]] <- data.frame(key,profile(i),row.names=NULL)
  widths <- genomic_interval(jk)
  labels[[name]] <- data.frame(key,ids,chr_lo=widths$lo,chr_hi=widths$hi,row.names=NULL)
  means[[name]] <- v
}

# 4. Difference of frequencies and ratio of frequencies are distinct.
# Omit a log-ratio interval if any of its denominators or numerators vanish.
for (test in tests) {
  a <- populations[[test$case]]
  b <- populations[[test$ref]]
  stopifnot(!length(intersect(sets[[test$case]]$i,sets[[test$ref]]$i)))
  key <- a$key
  # A difference spans two populations. The single-population chromosome
  # and central CpG counts are undefined on this row.
  key$n_chr <- NA_integer_
  key$centers <- NA_integer_
  key$ring_ref <- b$key$ring
  key$activity_ref <- b$key$activity
  key$n_ref <- b$key$n
  key$category <- test$category
  change <- genomic_interval(a$events-b$events)
  ratio <- a$events/ifelse(b$events>0,b$events,NA_real_)
  log_ci <- genomic_interval(log(ifelse(ratio>0,ratio,NA_real_)))
  first <- a$events[1, ]
  second <- b$events[1, ]
  tag <- paste(test$case,test$ref)
  risks[[tag]] <- data.frame(key,event=change$measure,n_event=round(first*key$n),
     ref_event=round(second*key$n_ref),fraction=first,ref_fraction=second,difference=change$value,
     lo=change$lo,hi=change$hi,ratio=ratio[1, ],ratio_lo=exp(log_ci$lo),ratio_hi=exp(log_ci$hi),row.names=NULL)
  widths <- genomic_interval(a$jack-b$jack)
  labels[[tag]] <- data.frame(key,ids,chr_lo=widths$lo,chr_hi=widths$hi,row.names=NULL)
  means[[tag]] <- a$pools-b$pools
}
# 5. Keep biological intervals alongside the genomic sensitivity.
header <- bind_rows(labels)
measurements <- do.call(rbind,unname(means))
effects <- data.frame(header,age_comparisons(t(measurements),pools),measurements,
                      row.names=NULL,check.names=FALSE)
print(filter(effects,panel=="ub",ring=="gain",sensitivity=="all",region=="core",
             mark=="total",activity %in% c("control_ac","no_control_ac")) %>%
        select(activity,category,ring_ref,activity_ref,n,adult,adult_lo,adult_hi))
write_precise(effects,file.path(tables,"activity_contrasts.tsv.gz"))
write_precise(bind_rows(profiles),file.path(tables,"activity_profiles.tsv.gz"))
write_precise(bind_rows(risks),file.path(tables,"activity_risks.tsv.gz"))
cat(length(sets),"populations and",length(tests),"direct comparisons in",tables,"\n")
