# 23_active_domains/section_23e_strata.R
# Is the apparent H3K27me3 excess visible at similar amounts of the other
# chromatin response or at the scale of whole active elements?
# Unit: active segment, and separately one contiguous active element.
# Inputs: the four independent-date profiles from 23a.
# Outputs: tables/grid_ub_x_ac.tsv, within_strata_contrasts.tsv, fixed
# acetylation-bin and element summaries, individual assignments.
# Working directory: research/R
# Rscript 23_active_domains/section_23e_strata.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("23_active_domains/segment_profiles.R")
out <- peak_result_dir("23_active_domains","tables")
pairs <- 1:4
levels_ac <- c("ac<=-0.5","-0.5<ac<=-0.2","-0.2<ac<=0.2","ac>0.2")
cells <- contrasts <- mirror <- elements <- assigned <- list()

# 23e.1  Use quintiles of base-pair coverage rather than segment count ----
# Each pair has different measurement dates. Recalculate cut points for
# the available preparations. Equal values enter the group above a cut.
for (p in pairs) {
  d <- read_pair(p)
  ub <- territory_cutoffs(d$ub_change,d$n_bins,5L)
  ac <- territory_cutoffs(d$ac_change,d$n_bins,5L)
  d[, ub_q:=findInterval(ub_change,ub)+1L]
  d[, ac_q:=findInterval(ac_change,ac)+1L]
  d[, ac_bin:=cut(ac_change,c(-Inf,-.5,-.2,.2,Inf),labels=levels_ac,right=TRUE)]
  assigned[[p]] <- d[,.(pair=p,seg,ub_q,ac_q,ac_bin,element,n_bins)]
  cells[[p]] <- d[,.(pair=p,n_seg=.N,bp=sum(n_bins)*50,
                     frac_ub_up_bp=sum(n_bins[ovl==1L])/sum(n_bins),
                     mean_ub_change=weighted.mean(ub_change,n_bins),
                     mean_ac_change=weighted.mean(ac_change,n_bins),
                     me3_effect=share_response(mut,ctrl,depth_mut[1],depth_ctrl[1])),
                 by=.(ub_q,ac_q)]
  stopifnot(nrow(cells[[p]])==25L)
  print(dcast(cells[[p]],ub_q~ac_q,value.var="me3_effect"))

  # 23e.2  Within one mark's quintiles, contrast extremes of the other ----
  # These are coarse comparisons. They do not enforce the moment balance
  # from 23b and 23c and can leave residual differences within a quintile.
  for (i in 1:5) {
    lo <- which(d$ub_q==i & d$ac_q==1L)
    hi <- which(d$ub_q==i & d$ac_q==5L)
    loss <- pair_response(d,lo)
    gain <- pair_response(d,hi)
    contrasts[[paste(p,"ub",i)]] <- data.table(pair=p,ub_q=i,me3_ac_loss_q1=loss,me3_ac_gain_q5=gain,
                                             ac_loss_minus_gain=loss-gain)
    lo <- which(d$ac_q==i & d$ub_q==1L)
    hi <- which(d$ac_q==i & d$ub_q==5L)
    loss <- pair_response(d,lo)
    gain <- pair_response(d,hi)
    contrasts[[paste(p,"ac",i)]] <- data.table(pair=p,ac_q=i,me3_ub_gain_q5=gain,me3_ub_loss_q1=loss,
                                             ub_gain_minus_loss=gain-loss)
  }
  for (flag in c(none=0L,invariant=3L,up=1L)) {
    name <- c("none","up","down","invariant")[flag+1L]
    for (bin in levels_ac) {
      index <- which(d$ovl==flag & d$ac_bin==bin)
      q <- d$n_bins[index]
      mirror[[paste(p,name,bin)]] <- data.table(pair=p,overlay=name,ac_bin=bin,n_seg=length(index),
           bp=sum(q)*50,mean_ub_change=if(length(index))weighted.mean(d$ub_change[index],q) else NA_real_,
           me3_effect=if(length(index))pair_response(d,index) else NA_real_)
    }
  }

  # 23e.3  Combine contiguous active territory before assigning the overlay ----
  # An element qualifies as gained when it touches at least one gained bin.
  # Untested elements have no overlap of any kind. Other elements remain
  # in the assignment file but out of this particular comparison.
  whole <- d[element>=0L,.(up=sum(n_bins[ovl==1L]),anycall=sum(n_bins[ovl>0L]),
                            q=sum(n_bins),M=sum(mut),C=sum(ctrl)),by=element]
  up <- whole[up>0]
  none <- whole[anycall==0]
  a <- share_response(up$M,up$C,d$depth_mut[1],d$depth_ctrl[1])
  b <- share_response(none$M,none$C,d$depth_mut[1],d$depth_ctrl[1])
  elements[[p]] <- data.table(pair=p,n_up_elements=nrow(up),n_none_elements=nrow(none),E_up=a,E_none=b,excess=a-b)
}
write_precise(rbindlist(cells),file.path(out,"grid_ub_x_ac.tsv"))
write_precise(rbindlist(contrasts,fill=TRUE),file.path(out,"within_strata_contrasts.tsv"))
write_precise(rbindlist(mirror),file.path(out,"mirror_ac_change.tsv"))
write_precise(rbindlist(elements),file.path(out,"element_level.tsv"))
fwrite(rbindlist(assigned),file.path(out,"strata_membership.tsv.gz"),sep="\t")
print(rbindlist(elements))
cat("Saved paired strata and whole-element contrasts under",out,"\n")
