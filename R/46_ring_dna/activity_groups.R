# 46_ring_dna/activity_groups.R
# Group memberships for comparing writer and product at a fixed DNA site.
# A direction can be corroborated by the earlier RING1B pair without a
# significant peak call in that pair. No DNA effect enters these flags.
ring_supported <- function(x,sign,mode="both") {
  check <- function(method,zone) {
    prefix <- paste(method,zone,sep="_")
    x[[paste0(prefix,"_primary_strict")]]==sign &
      x[[paste0(prefix,"_earlier_batch_d")]]*sign>0
  }
  if (mode=="replication")
    return(x$q30_near_earlier_batch_d*sign>0 & x$unique_near_earlier_batch_d*sign>0)
  zone <- if (mode=="4k") "local" else "near"
  both <- check("q30",zone) & check("unique",zone)
  if (mode=="H2A") both <- both & x$near_adult_ub_0_d>0 & x$near_adult_ub_1_d>0
  both
}

# Return four nonoverlapping populations for each criterion. Order is
# both active, both other, H2AK119ub-only active, H2AK119ub-only other.
activity_quartets <- function(x) {
  records <- list()
  for (panel in c("ring","ub")) {
    primary <- x$panel==panel & x$ub_direction=="gain"
    both <- primary & x$ring_direction=="gain"
    below <- primary & x$ring_direction=="other"
    criteria <- list(main=x$selected,high_CpG=x$N_core>=4 & x$N_flank>=6,
       clear_center=x$visible_200==1,isolated=x$isolated,no_6_8_9=!x$chrom %in% c("chr6","chr8","chr9"),
       distant=!x$cgi & x$tss_dist>2000,earlier_pair=!both | ring_supported(x,1,"replication"),
       strict=!both | ring_supported(x,1),strict_plus_ub=!both | ring_supported(x,1,"H2A"),P12=x$selected)
    for (spec in names(criteria)) {
      eligible <- criteria[[spec]]
      active <- if (spec=="P12") x$young_ac else x$ctrl_ac
      ids <- list(which(both & active & eligible),which(both & !active & eligible),
                  which(below & active & eligible),which(below & !active & eligible))
      if (min(lengths(ids))<10L) next
      stopifnot(!anyDuplicated(unlist(ids)))
      records[[paste(panel,spec)]] <- list(panel=panel,spec=spec,groups=ids)
    }
  }
  records
}

# All combinations used in the larger survey. No test at a site and a
# nonsignificant result at that site are distinct RING1B categories.
activity_populations <- function(x) {
  tests <- list(all=x$selected,counts=x$N_core>=3 & x$N_flank>=6,single=x$isolated,
     visible=x$visible_200==1,distant=!x$cgi & x$tss_dist>2000,near_island=x$distance_island<=2000,
     no_chr6_8_9=!x$chrom %in% c("chr6","chr8","chr9"),joint_Gu=x$gu_N_core>0,
     other_gains_10k=x$gains_10000>0,unclustered=x$gains_10000==0)
  stages <- list(any=x$selected,control_ac=x$ctrl_ac,no_control_ac=!x$ctrl_ac)
  additional <- list(loss_ac=x$ac_direction=="loss",no_peak_ac=x$ac_direction=="none",
        young_ac=x$young_ac,no_young_ac=!x$young_ac,ctrl_me3=x$ctrl_me3,
        ctrl_neither=!x$ctrl_me3 & !x$ctrl_ac,ac_me3=x$ctrl_ac & x$ctrl_me3)
  states <- c("gain","loss","other","none","all_other")
  sets <- list()
  for (panel in c("ring","ub")) for (state in states) {
    ring <- if (state=="all_other") x$ring_direction!="gain" else x$ring_direction==state
    base <- x$panel==panel & x$ub_direction=="gain" & ring
    if (!any(base)) next
    masks <- tests
    if (state %in% c("gain","loss")) for (mode in c("both","4k","replication","H2A"))
      masks[[paste0("raw_",mode)]] <- ring_supported(x,if (state=="gain") 1 else -1,mode)
    for (name in names(masks)) {
      activities <- if (name=="all") c(stages,additional) else stages
      for (activity in names(activities)) {
        ids <- which(base & masks[[name]] & activities[[activity]])
        if (length(ids)) sets[[paste(panel,state,name,activity)]] <- list(i=ids,
          key=data.frame(panel,ring=state,sensitivity=name,activity))
      }
    }
  }
  sets
}

# Return only pairs that actually exist. The reference changes either
# activity or direction of the RING1B test, never both at once.
activity_contrasts <- function(sets) {
  alternatives <- list(gain=c("other","loss","none","all_other"),loss="other")
  conditions <- c(control_ac="no_control_ac",loss_ac="no_peak_ac",young_ac="no_young_ac")
  eligible <- c("all","counts","single","visible","distant","near_island","no_chr6_8_9","joint_Gu")
  tests <- list()
  for (key in names(sets)) {
    x <- sets[[key]]$key
    if (x$activity %in% names(conditions)) {
      second <- paste(x$panel,x$ring,x$sensitivity,conditions[[x$activity]])
      if (second %in% names(sets))
        tests[[length(tests)+1L]] <- list(category="activity",case=key,ref=second)
    }
    if (x$sensitivity %in% eligible && x$activity!="ac_me3") {
      for (state in alternatives[[x$ring]]) {
        second <- paste(x$panel,state,x$sensitivity,x$activity)
        if (second %in% names(sets))
          tests[[length(tests)+1L]] <- list(category="ring",case=key,ref=second)
      }
    }
  }
  tests
}
