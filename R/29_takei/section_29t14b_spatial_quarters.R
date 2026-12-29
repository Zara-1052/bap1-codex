# 29_takei/section_29t14b_spatial_quarters.R
# Do summits in regions with high normal H3K27me2 acquire H3K27me3 more often?
# Unit    One representative summit or every eligible summit within a scored region.
# Inputs  29t14a enrolled sites and 29t02 normal image profiles.
# Outputs 29_takei/tables/transfer/ takei_sites_{median,fraction} event rates,
#         support, failures and per-site weights, plus fitted balance and membership.
# From research/R in mariner_env run
# Rscript 29_takei/section_29t14b_spatial_quarters.R

library(data.table)
setDTthreads(1L)
source("29_takei/site_profiles.R")
out <- transfer
adjustments <- c("unweighted","local","spatial")
modes <- c("median","fraction")
populations <- c("single","all")

# 29t14b.1  Compare first and last quarters by distinct image region ----
# Each representative is the most acetylated eligible center in its
# region. At a tied quartile keep every region at the cutoff. When
# including all sites, keep this definition and its unequal multiplicity.
single <- image_sites("median","single",add_contrasts=TRUE)
cut <- outer_sites(single,"Granule_H3K27me2")
test <- single[cut$keep]
print(test[,.(landmark,chrom,center,bin_id,Granule_H3K27me2,relative_new)][1:5])
print(event_comparison(test$chrom,cut$case,test$relative_new,"relative_new","single"))
cat("Median intensity cutoffs",cut$low,cut$high,"for",cut$bins,"distinct regions\n")

# 29t14b.2  Preserve event denominators separately from the fitted match ----
# The outcome is either a newly overlapping peak, movement across the
# earlier low me3 reference, or an increase exceeding one log2 unit.
# Use 10,000 draws of chromosomes. Suppress ratio limits when either
# group contains no event. This is an unadjusted frequency comparison.
site_events <- function(x,high,panel) {
  draws <- chromosome_draws(x$chrom,seed=551944L,draws=10000L)
  results <- lapply(events,function(endpoint) {
    rates <- event_comparison(x$chrom,high,x[[endpoint]],endpoint,panel,draws)
    if (min(rates$events_case,rates$events_other)==0) rates$rr_lo <- rates$rr_hi <- NA_real_
    rates
  })
  rbindlist(results)
}

# 29t14b.3  Check what remains after local and spatial matching ----
# Overlap weights use a logistic model for assignment to the upper
# group. The local model includes sequence, visibility, activity and
# chromatin response. The spatial model adds other normal image scores.
# A fit with complete separation cannot supply a matched estimate.
support_for <- function(data,field,threshold,fit) {
  x <- data[threshold$keep]
  h <- fit$high
  l <- fit$low
  measures <- c("ub_d","ac_d","me3_d","e_me3_d","k36me2_d","rna_d","relative_new",
                "cross","fraction","Granule_H3K27me2","Granule_H3K27me3","Granule_pol_vs_speckle")
  effects <- as.numeric(crossprod(h-l,as.matrix(x[,..measures])))
  table <- data.table(n=nrow(data),n_bins=threshold$bins,selected=nrow(x),selected_bins=uniqueN(x$bin_id),
       n_upper=sum(threshold$case),n_lower=sum(!threshold$case),ess_upper=1/sum(h^2),ess_lower=1/sum(l^2),
       max_smd=max(c(0,abs(fit$balance$weighted_smd))),threshold_high=threshold$high,threshold_low=threshold$low,
       exposure_high=sum(h*x[[field]]),exposure_low=sum(l*x[[field]]))
  cbind(table,as.data.table(as.list(setNames(effects,measures))))
}
for (mode in modes) {
  prefix <- file.path(out,paste0("takei_sites_",mode,"_"))
  rates <- weights <- support <- failed <- balance <- membership <- list()
  for (population in populations) {
    sites <- image_sites(mode,population,add_contrasts=TRUE)
    for (field in exposures) {
      threshold <- outer_sites(sites,field)
      x <- sites[threshold$keep]
      high <- threshold$case
      label <- data.table(profile=mode,exposure=field)
      rates[[length(rates)+1L]] <- cbind(label,site_events(x,high,population))
      membership[[length(membership)+1L]] <- cbind(label,population=population,
        sites[,.(landmark,bin_id)],value=sites[[field]],lower=threshold$low,upper=threshold$high,
        selected=threshold$keep,case=sites[[field]]>=threshold$high)
      for (policy in adjustments) {
        key <- data.table(profile=mode,population=population,predictor=field,rule=policy)
        design <- site_design(x,field,policy)
        fit <- tryCatch(overlap_weights(high,design),BalanceFailure=function(e)e)
        if (inherits(fit,"BalanceFailure")) {
          failed[[length(failed)+1L]] <- cbind(key,reason=conditionMessage(fit))
          next
        }
        support[[length(support)+1L]] <- cbind(key,support_for(sites,field,threshold,fit))
        weights[[length(weights)+1L]] <- cbind(x[,.(landmark,chrom,center,bin_id)],key,
                                             first=fit$high,second=fit$low)
        if (nrow(fit$balance)) balance[[length(balance)+1L]] <- cbind(key,fit$balance)
      }
    }
  }
  qc <- rbindlist(support)
  unsupported <- if (length(failed)) rbindlist(failed) else data.table(profile=character(),
                        population=character(),predictor=character(),rule=character(),reason=character())
  print(qc[predictor=="Granule_H3K27me2",
       .(profile,population,rule,selected,n_upper,n_lower,ess_upper,ess_lower,me3_d)])
  print(unsupported)
  write_precise(rbindlist(rates),paste0(prefix,"rates.tsv"))
  write_precise(qc,paste0(prefix,"support.tsv"))
  write_precise(unsupported,paste0(prefix,"unsupported.tsv"))
  write_precise(rbindlist(weights),paste0(prefix,"weights.tsv.gz"))
  write_precise(rbindlist(balance),paste0(prefix,"balance.tsv"))
  write_precise(rbindlist(membership),paste0(prefix,"eligibility.tsv.gz"))
  cat("Saved",mode,nrow(qc),"supported adjustments and",nrow(unsupported),"failures in",out,"\n")
}
