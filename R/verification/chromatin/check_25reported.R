# Rscript verification/chromatin/check_25reported.R
# Replay the historical 228 tests and their own bounds. Check the
# complete resulting table at printed six-decimal accuracy. Unrounded
# stage comparisons are in check_25recount.R and check_25tu.R.
source("verification/chromatin/compare_printed.R")
source("shared/precision.R")
out <- "verification/chromatin/recomputed"
t <- "22_ubiquitin/tables/temporal"
root <- "25_assays/tables"
audit <- "../reviews/opus_audit/fix_rerun/verify/results"
record <- function(q,m,r,s,limit=.002) {
  data.table(quantity=q,mine=m,reported=r,diff=m-r,ok=abs(m-r)<=limit,source=s)
}
review <- list()
raw <- fread(file.path(out,"summary.tsv"))
reported <- fread(file.path(t,"heldout_summary.tsv"))
reported[group=="canonical_ubUp_acDown",group:="canonical"]
reported[,quantity:=sub("ctrl_dev_(.*)","dev_\\1_heldout",quantity)]
agreement <- merge(raw,reported,by=c("group","quantity"),suffixes=c("_mine","_reported"))
for (k in c("mean","min","max")) {
  review[[k]] <- with(agreement,record(paste("temporal",group,quantity,k),get(paste0(k,"_mine")),
       get(paste0(k,"_reported")),"temporal_order/results/heldout_summary.tsv",ifelse(quantity=="n",0,.002)))
}
quoted <- data.table(group=rep(c("canonical","neither"),2L),quantity=rep(c("dev_ub_allctrl","dev_ac_allctrl"),each=2L),
                     printed=c(.449,.161,1.449,.839))
claims <- merge(raw,quoted)
review$quotes <- with(claims,record(paste("temporal",group,quantity,"mean (quoted, 3 dp)"),mean,printed,"fix_rerun README",.0006))
levels <- fread(file.path(out,"level_strata.tsv"))
other <- fread(file.path(root,"revisions/level_strata_compare.tsv"))[matching=="ctrl_ac_level_onedate"][order(q)]
panel <- fread(file.path(t,"figure_panelD.tsv"))[order(q)]
for (mark in c("ub","ac")) {
  field <- if(mark=="ub") "ub_eff_heldout" else "ac_eff"
  new <- levels[period=="new_heldout"][order(q)][[mark]]
  previous <- levels[period=="old_allctrl"][order(q)][[mark]]
  revised <- other[[paste0(field,"_new")]]
  x <- panel[[mark]]
  review[[paste0("new_",mark)]] <- record(paste0("level_strata new ",mark," q",0:9),new,revised,"level_strata.tsv")
  review[[paste0("panel_",mark)]] <- record(paste0("panelD ",mark," q",0:9),new,x,"figure_panelD.tsv")
  review[[paste0("test_",mark)]] <- record(paste0("level_strata(rerun) == panelD ",mark," q",0:9," (construction)"),
                                          revised,x,"consistency",1e-12)
  review[[paste0("old_",mark)]] <- record(paste0("level_strata OLD ",mark," q",0:9),previous,
           other[[paste0(field,"_old")]],"superseded/level_strata.tsv.halfpair")
}

# Matched contrasts under the complete and primary cohorts.
mine <- fread(file.path(out,"matched_summary.tsv"))
primary <- fread(file.path(root,"ring/matched_cohorts.tsv"))[pairs=="260810_only" & version=="fullpair"]
original <- fread("22_ubiquitin/tables/compartment/matched_contrasts.tsv")
original[,assay:=ifelse(mark=="ring1b","ring1b",paste(mark,age,sep="_"))]
for (cohort in c("all","260810")) {
  if (cohort=="all") {
    values <- original[,.(focal,pc,assay,mean,n_neg)]
    name <- "compartment/matched_contrasts.tsv"
    suffix <- ""
  } else {
    values <- primary[,.(focal,pc,assay="ring1b",mean=round(mean,6),n_neg)]
    name <- "fix_rerun ring1b_matched_all4_vs_260810.tsv"
    suffix <- " 260810-only"
  }
  z <- merge(mine[units==cohort],values,by=c("focal","pc","assay"),suffixes=c("_mine","_reported"))
  stem <- with(z,paste0("matched ",focal," ",pc," ",assay,suffix))
  review[[paste0("means",cohort)]] <- record(paste(stem,"mean"),z$mean_mine,z$mean_reported,name)
  review[[paste0("signs",cohort)]] <- record(paste(stem,"n_neg"),z$n_neg_mine,z$n_neg_reported,name,0)
}
# Recreate the originally quoted, preaudit pooled four-pair means.
hox <- fread(file.path(out,"hox_scaled_ring1b.tsv"))
earlier <- fread(file.path(root,"pairs/hox_check.tsv"))[assay=="RING1B_adult"]
d <- merge(hox,earlier,by.x="unit",by.y="pair",suffixes=c("_mine","_reported"))
review$adj <- with(d,record(paste("hox adj RING1B",unit),adj_hox_mine,adj_hox_reported,"ub_composition/results/hox_snr_check.tsv"))
review$raw <- with(d,record(paste("hox raw log2 RING1B",unit),raw_log2_hox,log2_share_ratio,"hox_snr_check.tsv",1e-4))
for (choice in c("all4","260810")) {
  keep <- d[choice=="all4" | startsWith(unit,"260810")]
  review[[paste0("avg",choice)]] <- record(paste("hox adj RING1B mean",choice),mean(keep$adj_hox_mine),
            mean(keep$adj_hox_reported),"hox_snr_check.tsv")
}
lab <- fread(file.path(out,"library_shares.tsv"))[assay=="ring1b"]
quiet <- lab[,.(effect=log2(s_quiet[geno=="mut"]/s_quiet[geno=="ctrl"])),by=unit]
plotted <- fread(file.path(root,"plots/polycomb_means.tsv"))[version=="pooled" & assay=="RING1B_adult"]
review$plot <- record(paste("figure_polycomb C RING1B",c("quiet","Hox"),"raw mean"),
             c(mean(quiet$effect),mean(hox$raw_log2_hox)),plotted$mean[match(c("Quiet chromatin","Hox clusters"),plotted$class)],
             "figure_polycomb_data.tsv")
all <- rbindlist(review)
stopifnot(all(all$ok),nrow(all)==228L)
write_precise(all,file.path(out,"report_comparisons.tsv"))
compare_printed("25r_reported",all,file.path(audit,"compare_reported.tsv"),"quantity","%.6f",
                c("mine","reported","diff"))
