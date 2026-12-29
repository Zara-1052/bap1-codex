# 29_visibility/section_29v22_acquired_peak_visibility.R
# Do newly called peaks occupy unusually observable neighborhoods?
# Unit    one active H2AK119ub gain summit among the 4,752 primary sites
# Inputs  29v01 visibility, 29r04 and 29r08 RING1B and H3K27me3 site evidence
# Outputs 29_visibility/tables/ visibility_tiers.tsv, restrictions, retained IDs and nine technical measures
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v22_acquired_peak_visibility.R

library(data.table)
setDTthreads(1L)
source("29_visibility/visibility_groups.R")
out <- visibility_root
d <- readRDS(file.path(raw_root,"ring_context.rds"))
ring <- readRDS(file.path(raw_root,"ring_signals.rds"))
visibility <- as.data.table(tsv_decimal(file.path(out,"visibility_summit.tsv.gz")))
limits <- c(-1,.05,.1,.2,.3,1)

# 29v22.1  Join the common active-site set to the measured visibility ----
# The joint predictor requires a high P12 H3K27me3 response and
# a low adult H3K36me2 response. The RING1B readout has three
# primary pairs. Retain the fourth, earlier control as a covariate.
outside <- visibility[!d,on="landmark"]
v <- visibility[match(d$landmark,landmark)]
stopifnot(identical(v$chrom,d$chrom),all(v$start+2000L==d$center),
          identical(d$landmark,ring$sites$landmark),!anyDuplicated(v$landmark))
d <- cbind(d,v[,..visibility_fields])
d[,joint:=early==3L & k36==1L]
primary <- ring$values$map30[,c(1:3,5:7)]
d[,(visible_ring):=as.data.table(primary)]
cat(nrow(outside),"broad windows outside this study\n")
print(d[,.(summits=.N,joint=sum(joint),acquired=sum(relative_new),both=sum(joint & relative_new))])

# 29v22.2  Right-closed fractions of hidden sequence ----
# The printed first lower bound was extended from -1 to -1.001
# in the original categorical display. Every fraction lies in [0,1].
d[,tier:=cut(fraction,limits,right=TRUE,include.lowest=TRUE,labels=FALSE)]
tiers <- d[,.(n=.N,joint=sum(joint),n_acquired=sum(relative_new),acquired_joint=sum(joint & relative_new),
    n_ring=sum(ring_gain),ring_acquired=sum(relative_new & ring_gain),n_cross=sum(cross),n_above_one=sum(GT1),
    median_delta=float32(median(me3_d)),typical_run=median(clear_mid),eligible180=mean(usable180)),by=tier][order(tier)]
tiers[,low:=c(-1.001,limits[2:5])[tier]]
tiers[,high:=limits[tier+1L]]
print(tiers[,.(low,high,n,n_acquired,n_ring,n_cross,eligible180)])
write_precise(tiers[,!"tier"],file.path(out,"visibility_tiers.tsv"))

# 29v22.3  Restrict eligibility before calculating rates ----
# The five held chromosomes form a separate check. A ratio interval
# is missing when either group has no events, even with a finite
# zero point estimate. Keep the tested counts in those rows.
masks <- d[,.(all=rep(TRUE,.N),N_le_5pc=fraction<=.05,N_le_10pc=fraction<=.1,
       N_gt_10pc=fraction>.1,none_in_401=mask401==0,none_in_1001=mask1001==0,
       eligible180=usable180>=.8,clear_2kb=clear_mid>=2000/4001,held)]
results <- list()
for (filter in names(masks)) {
  sets <- visible_groups(d[which(masks[[filter]])])
  for (exposure in names(sets)) {
    x <- sets[[exposure]]
    draws <- chromosome_draws(x$chrom,seed=551944L,draws=10000L)
    for (outcome in visible_events[[exposure]]) {
      z <- event_comparison(x$chrom,x$case,x[[outcome]],outcome,filter,draws)
      if (!z$events_case || !z$events_other) z$rr_lo <- z$rr_hi <- NA_real_
      results[[length(results)+1L]] <- cbind(exposure=exposure,z)
    }
  }
}
rows <- rbindlist(results)
print(rows[exposure=="joint" & endpoint=="relative_new",.(subset,n_case,n_other,events_case,events_other,rr,rr_lo,rr_hi)])
write_precise(rows,file.path(out,"visibility_restrictions.tsv"))
write_precise(cbind(d[,.(landmark,chrom,center,tier,joint)],masks),file.path(out,"visibility_filters.tsv.gz"))
fields <- unique(c("landmark","chrom","center","early","k36","joint",unlist(visible_events),
     unlist(visible_designs),visibility_fields,visible_ring))
saveRDS(d[,..fields],file.path(out,"event_predictors.rds"))
cat("Saved",nrow(rows),"visibility restrictions and the enrolled sites in",out,"\n")
