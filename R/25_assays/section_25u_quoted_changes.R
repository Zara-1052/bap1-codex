# 25_assays/section_25u_quoted_changes.R
# How do the original 52 quoted comparisons change when the input is corrected?
# Unit: one historical statement, with all numerical text derived here.
# Inputs: 22g–i, 25h and 25n summaries, 25s point data and 25t comparisons.
# Outputs: tables/revisions/quoted_values.tsv and the intermediate
# development estimates separating recovery from control reuse.
# Working directory: research/R
# Rscript 25_assays/section_25u_quoted_changes.R

# BAP1_PEAK_START=workbook uses the reconstructed interval starts from 92o.
# Results then go to 92_provenance/tables/overlay and 92_provenance/figures.
source("92_provenance/overlay_paths.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("25_assays/excess_share.R")
tab <- assay_root
out <- file.path(tab,"revisions")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
time <- "22_ubiquitin/tables/temporal"
s <- fread("25_assays/tables/revisions/heldout_summary_compare.tsv")
dates <- fread("25_assays/tables/revisions/effects_by_date_compare.tsv")
levels <- fread("25_assays/tables/revisions/level_strata_compare.tsv")
mc <- fread("25_assays/tables/revisions/compartment_matched_compare.tsv")
su <- fread("25_assays/tables/revisions/compartment_summary_compare.tsv")
hox <- fread(file.path(tab,"pairs/hox_check.tsv"))
keys <- fread(file.path(tab,"pairs/key_numbers.tsv"))[route=="pairs" & release=="reported" & cohort=="all"]
ring <- fread(file.path(tab,"ring/assay_cohorts.tsv"))
matched <- fread(file.path(tab,"ring/matched_cohorts.tsv"))[version=="fullpair" & pairs=="260810_only"]
panel <- fread(file.path(time,"figure_panelD.tsv"))[order(q)]
zones <- fread(file.path(time,"summit_zone_effects.tsv"))
poly <- fread(file.path(tab,"plots/polycomb_means.tsv"))
changes <- fread(file.path(time,"temporal_corrections.tsv"))
canonical <- "canonical_ubUp_acDown"
f3 <- function(x) sprintf("%+.3f",x)
limits <- function(x) paste(f3(min(x)),f3(max(x)),sep=" to ")
signs <- function(m,n,total) sprintf("%+.3f [%d/%d]",m,n,total)
# Numeric formatting here is limited to the original report. Use the
# preceding precision-preserving tables for further analyses.

# 25u.1  Separate the control-selection change from recovery of P12 pairs ----
development <- changes[group %in% c(canonical,"neither"),
  .(before_ac=mean(all_dev_ac_half),after_pairs_ac=mean(all_dev_ac_full),independent_ac=mean(ctrl_dev_ac_full),
    before_ub=mean(all_dev_ub_half),after_pairs_ub=mean(all_dev_ub_full),independent_ub=mean(ctrl_dev_ub_full)),by=group]
print(development)
write_precise(development,file.path(out,"development_stages.tsv"))
held <- function(side) {
  column <- paste0("mean_",side)
  estimate <- function(metric,group_id=canonical) s[group==group_id & quantity==metric,get(column)]
  spread <- function(metric) s[group==canonical & quantity==metric,
                                limits(c(get(paste0("min_",side)),get(paste0("max_",side))))]
  per_mark <- c(ub="ub",ac="ac")
  results <- list()
  for (mark_id in per_mark) {
    metric <- paste0("p12_",mark_id)
    results[[paste("P12",mark_id,"mean")]] <- f3(estimate(metric))
    results[[paste("P12",mark_id,"range")]] <- spread(metric)
  }
  for (mark_id in per_mark) {
    metric <- paste0("adult_",mark_id,"_heldout")
    results[[paste("Adult",mark_id,"mean and range")]] <- paste(f3(estimate(metric)),spread(metric),sep="; ")
  }
  for (mark_id in per_mark) {
    early <- estimate(paste0("p12_",mark_id))
    late <- estimate(paste0("adult_",mark_id,"_heldout"))
    results[[paste(mark_id,"fraction")]] <- sprintf("%.1f%%",100*early/late)
  }
  results[["Canonical count"]] <- sprintf("%.0f",estimate("n"))
  for (g in c("ubUp_acFlat","acDown_ubFlat"))
    results[[paste(g,"early pair of effects")]] <- sprintf("%+.3f; %+.3f (%.0f)",estimate("p12_ub",g),
                                                estimate("p12_ac",g),estimate("n",g))
  for (g in c(canonical,"neither")) for (m in c("ac","ub"))
    results[[paste(g,"development",m)]] <- f3(estimate(paste0("ctrl_dev_",m),g))
  for (m in c("ub","ac")) {
    z <- dates[age=="P12" & group=="canonical" & mark==m][order(date)]
    results[[paste("P12 date effects",m)]] <- paste(f3(z[[paste0("effect_",side)]]),collapse=" / ")
  }
  unlist(results)
}

# 25u.2  Compare activity deciles with the independently derived plot ----
deciles <- function(side) {
  z <- levels[matching=="ctrl_ac_level_onedate"][order(q)]
  a <- z[[paste0("ac_eff_",side)]]
  u <- z[[paste0("ub_eff_heldout_",side)]]
  ranges <- levels[matching=="ctrl_ub_level_seldates"][[paste0("ub_eff_heldout_",side)]]
  ends <- function(x) paste(f3(x[c(1,10)]),collapse=" -> ")
  low <- function(x) sprintf("%s (min %s)",ends(x),f3(min(x)))
  values <- zones[mark=="ub" & len=="mono"]
  height <- values$log2_mut_ctrl_mean[match(c("center","flank","mid","far"),values$zone)]
  c("ac by ac"=low(a),"ub by ac"=ends(u),"ub by ub"=limits(ranges),
    "D ub"=ends(panel$ub),"D ac"=low(panel$ac),"ub summit"=paste(f3(height),collapse=" / "))
}

# 25u.3  Preserve the published order of the 12 matched comparisons ----
grid <- data.table(mark=c(rep("ring1b",4),rep("me3",3),rep("ub",5)),
   age=c(rep("adult",4),rep("P12",6),rep("adult",2)),
   focal=c(rep("me3_only",3),"active",rep("me3_only",8)),
   pc=c("all","A(q3-4)","B(q0-1)","all","all","A(q3-4)","B(q0-1)","all","A(q3-4)","B(q0-1)","A(q3-4)","B(q0-1)"))
grid[,order:=.I]
picked <- merge(grid,mc,by=c("mark","age","focal","pc"),all.x=TRUE)[order(order)]
stopifnot(nrow(picked)==12L,!anyNA(picked$mean_old))
matched_values <- function(side) {
  x <- signs(picked[[paste0("mean_",side)]],picked[[paste0("n_neg_",side)]],picked[[paste0("n_units_",side)]])
  names(x) <- with(picked,paste(age,mark,focal,pc))
  impact <- function(x) {
    selected <- x[affected==TRUE]
    sprintf("max |change| %.4f; n_neg changes %d",max(abs(selected$change)),sum(selected$n_neg_changed))
  }
  c(x,"Matched overview"=if(side=="old") "-" else impact(mc),
      "Unmatched overview"=if(side=="old") "-" else paste0(sum(su$affected)," cells; ",impact(su)))
}

# 25u.4  The independent full-pair assay branch kept the same inputs ----
# Isolate the later instruction to use only the three 260810 pairs.
summarize_ring <- function(metric,cohort="260810_only") {
  row <- ring[quantity==metric & pairs==cohort]
  stopifnot(nrow(row)==1L)
  signs(round(row$mean,6),row$n_neg,row$n_units)
}
unchanged <- c()
for (a in c("H2AK119ub_adult_reference","H2AK119ub_P12","RING1B_adult","H3K27me3_P12","H3K27me3_adult"))
  unchanged[paste("Hox",a)] <- f3(hox[assay==a,mean(adj_hox)])
unchanged["Raw RING1B Hox"] <- summarize_ring("hox_raw","all4")
for (k in c("adj_me3_only","adj_hox","adj_ov_down","adj_ov_up"))
  unchanged[paste("RING1B",k)] <- f3(reported(keys[quantity==k & assay=="RING1B_adult",mean],4L))
for (k in c("ov_up","ov_down","hox","quiet")) {
  a <- if (k=="quiet") "H3K27me3_P12" else "H2AK119ub_P12"
  row <- keys[assay==a & quantity==k]
  unchanged[paste(a,k)] <- signs(reported(row$mean,4),row$n_negative,row$n_units)
}
unchanged["Earlier Polycomb figure rows"] <- paste(poly[version=="pooled",.N],"rows")
values <- function(side) c(held(side),deciles(side),matched_values(side),unchanged)
earlier <- values("old")
now <- values("new")
stopifnot(identical(names(earlier),names(now)),length(now)==52L)
rows <- data.table(row=seq_along(now),measurement=names(now),old=earlier,new=now)
rows[,changed:=fcase(old=="-","see note",old!=new,"yes",default="no")]
rows[,ring1b_260810_pairs_only_new:=NA_character_]
subset <- merge(grid[mark=="ring1b"],matched,by=c("focal","pc","mark","age"))[order(order)]
rows[row %in% 24:27,ring1b_260810_pairs_only_new:=signs(round(subset$mean,6),subset$n_neg,subset$n_units)]
extra <- c("hox_scaled","hox_raw","adj_me3_only","hox_scaled","adj_ov_down","adj_ov_up")
rows[row %in% c(40,43:47),ring1b_260810_pairs_only_new:=vapply(extra,summarize_ring,"")]
print(rows[changed!="no"])
fwrite(rows,file.path(out,"quoted_values.tsv"),sep="\t",na="NA")
cat("Saved the comparison of historical quotations in",out,"\n")
