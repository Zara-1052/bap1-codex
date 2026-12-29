# Rscript verification/chromatin/check_24j.R
# Every split, group size, support decision and missing cell must match.
# Signed log effects allow 1e-11 absolute for conversion, grouping and
# summation order. Fail any contrast changing sign.
source("verification/chromatin/compare_tables.R")
out <- "24_scale/tables/heldout"
trace <- "../investigations/ub_composition/lab_trace/results"
a <- "../reviews/opus_audit/code_delegates_1/results"
v <- "../reviews/opus_audit/code_delegates_1/verify/results"
rows <- fread(file.path(out,"split_effects.tsv"),na.strings="NA")
summary <- fread(file.path(out,"summary.tsv"))
excluded <- fread(file.path(out,"tile_exclusions.tsv"))
means <- fread(file.path(out,"tile_exclusion_means.tsv"))
check <- function(x,folder,target,key) {
  old <- fread(file.path(folder,paste0(target,".tsv")),na.strings=c("NA",""))
  columns <- names(old)
  real <- setdiff(columns,c(key,grep("^n($|_)",columns,value=TRUE)))
  compare_tables(paste0("24j_",target),x[,..columns],old,key,real,1e-11,
                 thresholds=list(diff=0,diff_mean=0))
}
early <- c("me3_all vs quiet_all","me3_all vs quiet_strict5","me3_noUbPeak vs quiet_strict5")
contrasts <- c(early[1:2],"me3_all vs quiet_strict_ctrlonly")
primary <- rows[scale=="fragcount" & density=="per_bin" & comparison %in% early]
check(primary,trace,"heldout_density",c("selection_dates","comparison","decile"))
check(summary[scale=="fragcount" & density=="per_bin" & comparison %in% early][,diff_mean:=diff],
      trace,"heldout_density_summary",c("comparison","decile"))
check(rows[scale!="midpoint" & comparison %in% contrasts],a,"c3_heldout_density_variants",
      c("selection_dates","comparison","scale","density","decile"))
check(summary[scale!="midpoint" & comparison %in% contrasts],a,"c3_heldout_density_summary",
      c("comparison","scale","density","decile"))
check(excluded[scale!="midpoint" & group %in% c("all","strict5","removed_by_outcome_sets")][,
        set:=paste0("quiet_",group)],a,"c3_strict_filter_decomposition",c("set","scale","selection_dates"))
aliases <- c(all="all",kept_strict5="strict5",removed_by_ub_outcome_any="touch_ub_outcome",
             removed_by_ub_outcome_only="only_ub",removed_not_by_ub_outcome="other_only_removed",
             removed_by_other_marks_or_ring1b_not_ub="other_only_removed")
z <- means[scale=="fragcount"][match(aliases,group)]
z <- z[,.(group=names(aliases),n=mean_n,ros=mean_effect,ros_min=minimum,ros_max=maximum)]
check(z,a,"c15_strict_family_groups","group")
family <- c(all="quiet_all",strict5="quiet_strict5(original)",other_only="quiet_strict_without_ub_outcome_sets")
summary[,quiet_subset:=sub("me3_all vs quiet_","",comparison)]
check(summary[scale=="fragcount" & density=="per_bin" & quiet_subset %in% names(family)][,
      filter:=unname(family[quiet_subset])],a,"c15_strict_family_matched",c("filter","decile"))

z <- fread(file.path(out,"midpoint_groups.tsv"))
z[group=="strict5",group:="strict5_kept"]
z[group=="other_only",group:="kept_without_ub_outcome_filter"]
check(z,v,"v3_groups","group")
hb <- excluded[scale=="midpoint" & group %in% c("near_selection_date_mut_peaks","heldout_mutpeaks"),
               .(selection=selection_dates,group,n_windows=n,ros_eval_mean=ros)]
hb[group=="heldout_mutpeaks",group:="kept_heldout_filter"]
check(hb,v,"v3_heldout_mutpeak_groups",c("selection","group"))
mid <- rows[scale=="midpoint"]
mid[,quiet_subset:=sub("me3_all vs quiet_","",comparison)]
mid[,selection:=selection_dates]
mid[is.na(n_quiet),n_quiet:=0L]
mid[is.na(n_me3),n_me3:=0L]
mid[,unit:=ifelse(density=="per_bin","per_bin","per_nonN_base")]
s <- summary[scale=="midpoint"]
s[,unit:=ifelse(density=="per_bin","per_bin","per_nonN_base")]
s[,diff_mean:=diff]
groups <- c("all","strict5","heldout_mutpeaks","other_only")
check(mid[density=="per_bin" & quiet_subset %in% groups],v,"v3_matched_deciles",
      c("selection","quiet_subset","decile"))
check(s[density=="per_bin" & quiet_subset %in% groups],v,"v3_matched_summary",c("quiet_subset","decile"))
keep <- c("strict5","heldout_mutpeaks")
check(mid[quiet_subset %in% keep],v,"v7_density_unit_deciles",c("selection","unit","quiet_subset","decile"))
check(s[quiet_subset %in% keep],v,"v7_density_unit_summary",c("unit","quiet_subset","decile"))
