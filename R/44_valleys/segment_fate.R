# 44_valleys/segment_fate.R
source("44_valleys/held_out.R")
source("shared/intervals.R")
source("46_ring_dna/pool_effects.R")
fate_fields <- c("ctrl_ac","young_ac","ctrl_me3","young_me3","log_n","visible_200","visible_500",
      "near_adult_ac_c","near_adult_ac_d","near_adult_ub_d","near_adult_atac_c","near_adult_atac_d",
      "near_adult_me3_c","near_adult_me3_d","near_adult_k36me2_d","near_adult_z_d","near_adult_gst_d",
      "near_P12_ac_c","near_P12_ac_d","near_P12_me3_c","near_P12_me3_d","near_P12_ub_d",
      "near_adult_ring_d","q30_near_earlier_batch_d","unique_near_earlier_batch_d",
      "P20","P14","P10","P21","P7","Zhao","Laas","access_gain","ac_gain","ub_gain","me3_gain",
      "ring_near","outside_cgi")
# Link normal developmental histones by the full summit key before
# assigning any effect. All states are already fixed by control DNA.
fate_sites <- function() {
  x <- readRDS("46_ring_dna/tables/properties.rds")
  normal <- data.table::fread("46_ring_dna/tables/normal_features.tsv.gz",data.table=FALSE,na.strings="NA")
  for (key in c("panel","row","chrom","center")) stopifnot(all(normal[[key]]==x[[key]]))
  for (field in c("P20","P14","P10","P21","P7","Zhao","Laas")) x[[field]] <- normal[[field]]
  x$log_n <- log2(x$N_core)
  x$access_gain <- x$atac_direction=="gain"
  x$ac_gain <- x$ac_direction=="gain"
  x$ub_gain <- x$ub_direction=="gain"
  x$me3_gain <- x$me3_direction=="gain"
  x$ring_near <- x$gains_10000>0
  x$outside_cgi <- x$distance_island>2000
  stopifnot(all(is.finite(as.matrix(x[fate_fields]))))
  x
}
fate_cohorts <- function(x) {
  yes <- x$ring_direction=="gain"
  no <- x$ring_direction=="other"
  ub <- x$ub_direction=="gain"
  ac <- x$ctrl_ac
  list(R_gain=yes,R_below=no,Ub_R_gain=ub & yes,Ub_R_below=ub & no,
       outside_Ub_gain=!ub & yes,H2A_below=x$ub_direction=="other" & yes,
       inactive_both=ub & yes & !ac,inactive_ub=ub & no & !ac,
       active_both=ub & yes & ac,active_ub=ub & no & ac)
}
# The summit is early-only if its base is excluded from every adult low
# region. A separate test asks if ANY part of the early region remains.
transition <- function(regions,assignments,early,late,cutoff,n) {
  sources <- control_regions(assignments,early,late,cutoff,n)
  u <- sources$P12$low_region
  v <- sources$adult$low_region
  good <- regions$cut==cutoff & regions$eligible
  p12 <- regions[good & regions$source==paste0("P12_",early), ]
  adult <- regions[good & regions$source==paste0("adult_",late), ]
  stopifnot(all(u[u>=0] %in% p12$id),all(v[v>=0] %in% adult$id))
  overlap <- overlaps_bed(p12,adult)
  retained <- u %in% p12$id[overlap]
  only <- u>=0 & v<0
  stopifnot(all(retained[u>=0 & v>=0]))
  groups <- list(early_only=only,retained_part=only & retained,no_remnant=only & !retained,
      both=u>=0 & v>=0,adult_only=u<0 & v>=0,outside=u<0 & v<0,
      other_than_early_only=!only,all=rep(TRUE,n))
  distinct <- groups[2:6]
  stopifnot(all(Reduce("+",distinct)==1L))
  state <- names(distinct)[max.col(do.call(cbind,distinct),ties.method="first")]
  list(groups=groups,state=state,young_region=u,old_region=v)
}
fate_measures <- function(sites,early,late) {
  values <- held_dna(sites,early,late)
  for (time in c("adult","normal","interaction"))
    values[[paste0("spatial_total_",time)]] <- values[[paste0("core_total_",time)]] -
                                             values[[paste0("flank_total_",time)]]
  for (key in c("core_total_adult","core_total_normal","core_total_mut_age")) {
    values[[paste0(key,"_above5")]] <- values[[key]]>5
    values[[paste0(key,"_below5")]] <- values[[key]]< -5
  }
  cbind(values,sites[fate_fields])
}
