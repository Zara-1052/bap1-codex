# 29_raw/section_29r21_acquisition_histories.R
# How often was a newly covered adult summit already different at P12?
# Unit    one active H2AK119ub summit with its P12 peak, count test, level and adult RING1B support
# Inputs  29j01 event labels, 29r04 RING1B support, 29r16–18 P12 tests and 29r20 independent peak histories
# Outputs 29_raw/tables/history/ all sites, 54 acquired sites, subgroup counts and chromosome rate intervals
# From research/R in mariner_env run
# Rscript 29_raw/section_29r21_acquisition_histories.R

library(data.table)
setDTthreads(1L)
source("29_raw/me3_states.R")
source("29_raw/summit_fragments.R")
out <- file.path(raw_root,"history")
d <- joint_sites()
peaks <- readRDS(file.path(out,"p12_memberships.rds"))
early <- raw_table("early","site_map30.tsv.gz")
historical <- raw_table("early","robust_sites.tsv.gz")
complete <- as.data.table(tsv_decimal(file.path(raw_space,"complete/raw_early_robust_sites.tsv.gz")))
ring <- fread(file.path(raw_root,"ring_site_support.tsv.gz"))
stopifnot(identical(peaks$landmark,d$landmark),identical(ring$landmark,d$landmark),
          !anyDuplicated(early$landmark),!anyDuplicated(historical$landmark))

# 29r21.1  Rejoin the two age comparisons without discarding untested sites ----
# The full eight-model check changed some adult sign labels in 29r17.
# Confirm its P12 version and the original labels agree before using
# the corrected P12 values in the history analysis.
indices <- match(d$landmark,early$landmark)
stopifnot(!anyNA(indices),identical(early$landmark,historical$landmark),
          identical(early$landmark,complete$landmark),identical(d$relative_new,early$new_site[indices]))
tests <- c("gain","loss","large_gain","large_loss","positive_both","negative_both","all_up","all_down",
           "ref_ctrl","ref_mut","ref_enter","below","above","uncertain","logFC","FDR")
robust <- c("always_gain","always_loss","always_pos","always_neg","always_positive_both","always_negative_both")
for (field in robust) stopifnot(identical(historical[[field]],complete[[field]]))
extra <- setdiff(names(peaks),names(d))
d <- cbind(d,peaks[,..extra],setnames(early[indices,..tests],paste0("raw_",tests)),complete[indices,..robust])
d[,stringent_ring:=ring$ring_gain & ring$map30_both_strict & ring$unique_both_strict]
stopifnot(sum(d$stringent_ring & d$relative_new)==17L)
d[,any_P12_support:=P12_me3_mut_n>0]
d[,both_P12_support:=P12_me3_mut_n1>0 & P12_me3_mut_n2>0]
d[,P12_new_with_batch_support:=P12_me3_new & both_P12_support]
d[,P12_ctrl_none:=P12_me3_ctrl_n==0]
d[,P12_exclusive:=P12_new_with_batch_support & P12_ctrl_none]
d[,P12_new_ub:=P12_me3_new & P12_ub_mut]
d[,P12_new_ac_ctrl:=P12_me3_new & P12_ac_ctrl]
d[,P12_new_ac_mut:=P12_me3_new & P12_ac_mut]
d[,P12_new_raw:=P12_me3_new & raw_gain]
d[,P12_raw_without_peak:=!P12_me3_ctrl & !P12_me3_mut & raw_gain]
print(d[relative_new==TRUE,.(adult=.N,early_gain=sum(raw_gain),repeated=sum(always_gain)),
        by=.(P12_me3_ctrl,P12_me3_mut)])

# 29r21.2  Distinguish repeated calls, measured direction and absolute level ----
# Every numerator below is a binary event. The case label is the
# adult acquisition. The counter-group includes all remaining sites
# within the selected scope. A zero-event arm has no ratio interval.
sets <- list(main=rep(TRUE,nrow(d)),held=d$held,no_chr9=d$chrom!="chr9",
       P12_control_negative=!d$P12_me3_ctrl,P12_control_peak=d$P12_me3_ctrl,P12_ac=d$P12_ac_ctrl)
events <- c(as.vector(outer(c("ctrl","mut","new","lost"),c("ub","ac","me3"),
                       function(name,mark) paste("P12",mark,name,sep="_"))),
    "P12_me3_ctrl_4kb","P12_me3_mut_4kb","P12_me3_new_4kb","P12_me3_new_rebuild","any_P12_support",
    "both_P12_support","P12_new_with_batch_support","P12_ctrl_none","P12_exclusive","P12_new_ub",
    "P12_new_ac_ctrl","P12_new_ac_mut","P12_new_raw","P12_raw_without_peak","raw_gain","raw_loss",
    "raw_large_gain","raw_positive_both","raw_negative_both","raw_all_up","raw_ref_enter","raw_below","raw_above",
    robust,"ring_gain","stringent_ring")
rates <- list()
for (scope in names(sets)) {
  x <- d[sets[[scope]]]
  case <- x$relative_new
  if (!any(case) || all(case)) next
  draws <- chromosome_draws(x$chrom,551944L,10000L)
  comparisons <- rbindlist(lapply(events,function(field)
        event_comparison(x$chrom,case,x[[field]],field,scope,draws)))
  comparisons[events_case==0L | events_other==0L,c("rr_lo","rr_hi"):=list(NA_real_,NA_real_)]
  rates[[scope]] <- comparisons
}
estimates <- rbindlist(rates)
print(estimates[subset=="main" & endpoint %in% c("P12_me3_new","raw_gain","always_gain","stringent_ring"),
               .(endpoint,events_case,n_case,events_other,n_other,rr,rr_lo,rr_hi)])

# 29r21.3  Compare first from adult to young, then from young to adult ----
# Selecting on the adult event makes adult contrasts descriptive.
# Reverse the conditioning to ask how frequently a P12-only mutant
# peak recurs at the same location in the adult comparison.
groups <- list(primary=rep(TRUE,nrow(d)),new=d$relative_new,rest=!d$relative_new,
  new_held=d$relative_new & d$held,new_P12_both=d$relative_new & d$P12_me3_ctrl & d$P12_me3_mut,
  new_P12_new=d$relative_new & d$P12_me3_new,
  new_P12_neither=d$relative_new & !d$P12_me3_ctrl & !d$P12_me3_mut,
  new_ring=d$relative_new & d$stringent_ring,new_nonring=d$relative_new & !d$stringent_ring,
  P12_new=d$P12_me3_new,P12_other=!d$P12_me3_new)
track <- c("e_me3_c","e_me3_d","e_ac_c","e_ac_d","e_ub_d","me3_c","me3_d","ub_d","ac_d","k36me2_d")
counts <- c("raw_ref_ctrl","raw_ref_mut","raw_logFC")
summary <- rbindlist(lapply(groups,function(i) {
  x <- d[i]
  n <- x[,lapply(.SD,sum),.SDcols=events]
  medians <- cbind(x[,lapply(.SD,function(v)float32(median(v,na.rm=TRUE))),.SDcols=track],
                   x[,lapply(.SD,median,na.rm=TRUE),.SDcols=counts])
  setnames(medians,paste0(names(medians),"_median"))
  cbind(data.table(n=nrow(x),adult_new=sum(x$relative_new)),n,medians)
}),idcol="group")
print(summary[,.(group,n,adult_new,P12_me3_new,raw_gain,always_gain,stringent_ring)])
fields <- unique(c("landmark","chrom","center","held","relative_new","stringent_ring","e_me3_d","e_ub_d",
      "e_ac_d","ub_d","ac_d","me3_d","k36me2_d",grep("^(P12_|raw_|always_)",names(d),value=TRUE),events))
sites <- d[,..fields]
write_precise(estimates,file.path(out,"history_rates.tsv"))
write_precise(summary,file.path(out,"history_overview.tsv"))
write_precise(sites,file.path(out,"history_sites.tsv.gz"))
write_precise(sites[relative_new==TRUE],file.path(out,"history_acquired.tsv"))
fwrite(cbind(data.table(landmark=d$landmark),as.data.table(groups)),
       file.path(out,"history_membership.tsv.gz"),sep="\t")
cat("Saved P12 evidence at all",nrow(d),"adult sites under",out,"\n")
