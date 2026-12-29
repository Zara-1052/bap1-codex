# 29_raw/section_29r08_repeated_ring_calls.R
# Do gains with complete RING1B ordering in two cohorts concentrate at acquired H3K27me3 sites?
# Unit    an H2AK119ub summit with a called gain, quantitative ordering or both
# Inputs  29r04 site support, 29r07 25 kb representatives, 29j01 relative signals and 29_contacts annotation
# Outputs 29_raw/tables/ event sets, overlap sensitivity, full-precision bins and published gradient
# From research/R in mariner_env run
# Rscript 29_raw/section_29r08_repeated_ring_calls.R

library(data.table)
setDTthreads(1L)
source("29_raw/summit_fragments.R")
out <- raw_root
d <- joint_sites()
x <- as.data.table(tsv_decimal(file.path(out,"ring_site_support.tsv.gz")))
masks <- fread(file.path(out,"ring_omissions.tsv.gz"))
controls <- read_intervals(anchor_paths()["epi_me3"])
limits <- as.data.table(tsv_decimal(file.path(joint_root,"joint_references.tsv")))
stopifnot(identical(x$landmark,d$landmark),identical(masks$landmark,d$landmark),
        all(d$relative_new==x$relative_new),all(d$ring_gain==x$ring_gain))
fields <- c("map30_LFC","map30_plus","map30_minus","map30_both_positive","map30_all_positive","map30_both_strict",
            "unique_both_strict","unique_plus","map30_all_negative","earlier_ctrl","primary_ctrl","primary_mut")
selected <- x[,..fields]
d[,(fields):=selected]

# 29r08.1  Require two measurements with and without identical endpoints ----
# A called gain need not imply both complete ordering in the primary
# libraries and agreement in the earlier pair. A strict response can
# also occur at an untested summit. Preserve each definition.
d[,confirmed:=ring_gain & map30_both_strict]
d[,positive_plot:=ring_d>0]
d[,no_test:=!ring_touched]
d[,balanced:=primary_mut-primary_ctrl]
d[,recurring:=map30_both_strict & unique_both_strict]
d[,reproducible:=ring_gain & recurring]
d[,adjacent_ctrl:=touching(centered_region(d,10000L),controls)>0L]
d[,lnrefmut:=log2(ref_mut+.025)]
d[,lnrefctrl:=log2(ref_ctrl+.025)]
print(d[,.(n=.N,tested=sum(ring_touched),called=sum(ring_gain),ordered=sum(map30_both_strict),
           repeated=sum(recurring),called_and_repeated=sum(reproducible)),by=relative_new])
saveRDS(d,file.path(out,"ring_context.rds"))

# 29r08.2  Keep the original summit universe visible beside each restriction ----
# The control-isolated subset has no overlap within 10 kb of an
# existing control peak. The distal subset excludes promoters and
# CpG islands. Other restrictions retain the same event definitions.
exposures <- list(new=d$relative_new,reference_cross=d$cross,high_me3=d$me3_d>1,joint=d$early==3L & d$k36==1L)
populations <- list(all=rep(TRUE,nrow(d)),no_chr9=d$chrom!="chr9",isolated_from_control=!d$adjacent_ctrl,
        retained_ac=d$epi_ac_mut,lost_ac=!d$epi_ac_mut,no_CGI=!d$cgi,distal=d$tss_dist>2000L & !d$cgi,
        one_per_25k=masks$one_per_bin)
readouts <- c("confirmed","reproducible","ring_gain","ring_loss","map30_both_strict","recurring","ring_touched",
              "map30_plus","map30_minus","positive_plot","epi_ac_mut","ac_loss")
estimates <- list()
for (group in names(populations)) {
  keep <- populations[[group]]
  y <- d[keep]
  draws <- chromosome_draws(y$chrom,551944L,10000L)
  for (definition in names(exposures)) {
    if (definition!="new" && group!="all") next
    cases <- exposures[[definition]][keep]
    rates <- rbindlist(lapply(readouts,function(k)
       event_comparison(y$chrom,cases,y[[k]],k,group,draws)))
    rates[,exposure:=definition]
    rates[events_case==0L | events_other==0L,c("rr_lo","rr_hi"):=list(NA_real_,NA_real_)]
    estimates[[length(estimates)+1L]] <- rates
  }
}
comparisons <- rbindlist(estimates)
print(comparisons[endpoint=="reproducible",.(subset,exposure,events_case,n_case,events_other,n_other,rr,rr_lo,rr_hi)])
write_precise(comparisons,file.path(out,"ring_overlap_sensitivity.tsv"))
fwrite(cbind(data.table(landmark=d$landmark),as.data.table(exposures),as.data.table(populations)),
       file.path(out,"ring_populations.tsv.gz"),sep="\t")

# 29r08.3  Inspect the H3K27me3 level at which the events concentrate ----
# Use the exact tenth percentile of the independent peak reference
# from 29j01. The historical table labels this edge to three decimals
# even though assignment used the entire value. Check both memberships.
p10 <- limits[group=="reference" & quantile==.10,threshold]
breaks <- c(0,.025,.05,.10,.25,p10,1,Inf)
bins <- findInterval(d$ref_mut,breaks)
shown <- findInterval(d$ref_mut,round(breaks,3L))
stopifnot(length(p10)==1L,all(bins>=1L & bins<length(breaks)))
members <- d[,.(landmark,ref_mut,relative_new,ring_gain)]
members[,c("bin","display_bin","left","right"):=list(bins,shown,breaks[bins],breaks[bins+1L])]
print(members[bin!=display_bin])
write_precise(members,file.path(out,"ring_gradient_bins.tsv.gz"))
groups <- list(all=rep(TRUE,nrow(d)),new=d$relative_new,other=!d$relative_new)
report <- list()
for (group in names(groups)) {
  y <- copy(d)
  y[,bin:=bins]
  use <- groups[[group]]
  # The original medians of the plotted tracks retained single
  # precision. The calculation in map30_LFC remains double.
  by_level <- y[use,.(n=.N,n_chrom=uniqueN(chrom),n_gain=sum(ring_gain),n_loss=sum(ring_loss),
       n_untested=sum(no_test),concurrent=sum(reproducible),complete_order=sum(map30_both_strict),
       positive=sum(map30_plus),median_d=median(map30_LFC),median_plot=float32(median(ring_d)),
       med_me3=float32(median(me3_d)),med_ac=float32(median(ac_d)),ac_mutant_peak=sum(epi_ac_mut)),by=bin][order(bin)]
  by_level[,c("low","high"):=list(breaks[bin],breaks[bin+1L])]
  report[[group]] <- by_level[,!"bin"]
}
gradient <- rbindlist(report,idcol="group")
write_precise(gradient,file.path(out,"ring_gradient_full.tsv"))
published <- copy(gradient)
published[,c("low","high"):=list(round(low,3L),round(high,3L))]
print(published[group=="all"])
write_precise(published,file.path(out,"ring_gradient.tsv"))

# 29r08.4  Link the two event types to their genomic annotation ----
# Copy the original 29r04 gene labels only after matching the summit
# IDs. Multiple overlapping types remain separate from nearest gene.
fields <- c("landmark","chrom","center","relative_new","ref_ctrl","ref_mut","cross","epi_ac_mut","ac_loss",
    "ub_d","ac_d","atac_d","e_me3_d","me3_d","k36me2_d","k36me3_d","pc_d","mc_d","hmc_d","sum_d",
    "ring_c","ring_m","ring_d","ring_touched","ring_gain","ring_loss","map30_both_strict","map30_plus",
    "map30_minus","unique_both_strict","reproducible","adjacent_ctrl")
events <- d[relative_new | ring_gain,..fields]
labels <- x[,.(landmark,nearest_name,nearest_type,all_name,all_gene_type)]
annotated <- merge(events,labels,by="landmark",sort=FALSE)
stopifnot(nrow(annotated)==nrow(events),!anyDuplicated(annotated$landmark))
write_precise(annotated[order(chrom,center)],file.path(out,"ring_events.tsv"))
cat("Saved",nrow(annotated),"acquisition or RING1B event sites under",out,"\n")
