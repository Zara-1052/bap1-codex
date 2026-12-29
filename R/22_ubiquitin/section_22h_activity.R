# 22_ubiquitin/section_22h_activity.R
# Do more active control elements gain a larger share of H2AK119ub?
# Unit: a control H3K27ac element assigned to a control-signal decile.
# Inputs: full and earlier 22g peak counts, study labels and element effects.
# Outputs: temporal/level_strata.tsv, figure_panelD.tsv, decile assignments,
# historical counterparts and separate developmental-control ledgers.
# Working directory: research/R
# Rscript 22_ubiquitin/section_22h_activity.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/temporal_effects.R")
out <- "22_ubiquitin/tables"
main <- file.path(out,"temporal")
preceding <- file.path(out,"historical/temporal")
ub_dates <- list(c("2023-09-27","2024-07-25"),c("2024-01-03","2025-05-14"))

# 22h.1  Assign control levels without using the measurement of change ----
# H2AK119ub has two choices of two training dates. H3K27ac has three
# choices of one. Assess genotype effects in the complementary dates.
# Keep the initial reused-control analysis to measure regression to the mean.
for (previous in c(FALSE,TRUE)) {
  destination <- if (previous) preceding else main
  libraries <- fread(file.path(destination,"libraries.tsv"),colClasses=list(character="date"))
  counts <- fread(file.path(destination,"peak_counts.tsv.gz"))
  effects <- fread(file.path(destination,"element_effects.tsv.gz"))[base_ok==TRUE]
  include <- match(effects$id,counts$id)
  stopifnot(!anyNA(include),!anyDuplicated(counts$id))
  cpm <- sweep(as.matrix(counts[include,libraries$name,with=FALSE])+.5,2L,libraries$readable_total,"/")*1e6
  ac_dates <- sort(unique(libraries[mark=="ac" & age=="adult",date]))
  stopifnot(setequal(unlist(ub_dates),libraries[mark=="ub" & age=="adult",date]))
  observed <- assignments <- comparisons <- curves <- list()
  all_ub <- genotype_effect(cpm,libraries,select_libraries(libraries,"ub","adult"))

  # The condition holding all other controls fixed is important. The
  # level of ac must come from a different date than ac genotype change.
  for (i in 1:2) {
    selection <- ub_dates[[i]]
    testing <- ub_dates[[3L-i]]
    level <- rowMeans(cpm[,select_libraries(libraries,"ub","adult",selection,"ctrl"),drop=FALSE])
    ub_decile <- expression_decile(log2(level))
    ub_effect <- genotype_effect(cpm,libraries,select_libraries(libraries,"ub","adult",testing))
    ub_dev <- normal_development(cpm,libraries,"ub",testing)
    dates <- paste(selection,collapse="|")
    stratifiers <- list(ctrl_ub_level_seldates=list(q=ub_decile,ac=effects$adult_ac,
                                               dev_ac=effects$ctrl_dev_ac,split=dates))
    if (previous) {
      stratifiers$ctrl_ac_level <- list(q=expression_decile(log2(effects$ctrl_adult_ac_cpm)),
                                       ac=effects$adult_ac,dev_ac=effects$ctrl_dev_ac,split=dates)
    } else {
      for (date in ac_dates) {
        other <- setdiff(ac_dates,date)
        selection_ac <- select_libraries(libraries,"ac","adult",date,"ctrl")
        ac_level <- log2(rowMeans(cpm[,selection_ac,drop=FALSE]))
        ac_decile <- expression_decile(ac_level)
        ac_effect <- genotype_effect(cpm,libraries,select_libraries(libraries,"ac","adult",other))
        ac_dev <- normal_development(cpm,libraries,"ac",other)
        stratifiers[[date]] <- list(q=ac_decile,ac=ac_effect,dev_ac=ac_dev,
                                    split=paste0("ub:",dates,"|ac:",date))

        # Panel D instead uses all ub dates because only the ac level
        # selects sites. This is a distinct estimand from ub held out too.
        if (i==1L) {
          curve <- data.table(q=ac_decile,ub=all_ub,ac=ac_effect,dev_ac_all_ctrls=effects$ctrl_dev_ac,
                              dev_ac_heldout_ctrls=ac_dev,full_ac=effects$adult_ac)
          curves[[date]] <- curve[,lapply(.SD,mean),by=q][,level_date:=date]
        }
      }
    }
    for (name in names(stratifiers)) {
      s <- stratifiers[[name]]
      label <- if (name %in% ac_dates) "ctrl_ac_level_onedate" else name
      key <- paste(name,i)
      assignments[[key]] <- data.table(id=effects$id,q=s$q,stratifier=label,split=s$split)
      measured <- data.table(q=s$q,ub_eff_heldout=ub_effect,ac_eff=s$ac,
                             p12_ub=effects$p12_ub,p12_ac=effects$p12_ac,
                             dev_ub=effects$ctrl_dev_ub,dev_ac=effects$ctrl_dev_ac)
      observed[[key]] <- measured[,lapply(.SD,mean),by=q][,c("stratifier","split"):=list(label,s$split)]
      # The original dev_ub and dev_ac fields still included controls
      # used to select the level. Recompute them on the complementary
      # dates separately. Keep this sensitivity out of the source replay.
      measured[,c("dev_ub","dev_ac"):=list(ub_dev,s$dev_ac)]
      comparisons[[key]] <- measured[,lapply(.SD,mean),by=q][,c("stratifier","split"):=list(label,s$split)]
    }
  }
  table <- rbindlist(observed)
  print(table[,.(ub=mean(ub_eff_heldout),ac=mean(ac_eff)),by=.(stratifier,q)][order(stratifier,q)])
  write_precise(table,file.path(destination,"level_strata.tsv"))
  fwrite(rbindlist(assignments),file.path(destination,"decile_assignments.tsv.gz"),sep="\t")
  if (!previous) {
    write_precise(rbindlist(comparisons),file.path(destination,"level_strata_independent_controls.tsv"))
    curves <- rbindlist(curves)
    panel <- curves[,.(ub=mean(ub),ac=mean(ac)),by=q][order(q)]
    control_change <- curves[,.(dev_ac_all_ctrls=mean(dev_ac_all_ctrls),
                                 dev_ac_heldout_ctrls=mean(dev_ac_heldout_ctrls)),by=q][order(q)]
    control_change[, difference:=dev_ac_heldout_ctrls-dev_ac_all_ctrls]
    print(panel)
    print(control_change)
    write_precise(curves,file.path(main,"activity_by_date.tsv"))
    write_precise(panel,file.path(main,"figure_panelD.tsv"))
    write_precise(control_change,file.path(main,"level_strata_devac_leak.tsv"))
  }
}

# 22h.2  Quantify the effect of separating the ac level and change dates ----
# Adult fragments did not change when the P12 half-pair files were fixed.
# This isolates the ac stratification and holdout change in adult samples.
earlier <- fread(file.path(preceding,"level_strata.tsv"))[stratifier=="ctrl_ac_level",
                      .(reuse_ac=mean(ac_eff),reuse_ub=mean(ub_eff_heldout)),by=q]
updated <- fread(file.path(main,"level_strata.tsv"))[stratifier=="ctrl_ac_level_onedate",
                      .(held_ac=mean(ac_eff),held_ub=mean(ub_eff_heldout)),by=q]
comparison <- merge(earlier,updated,by="q")
comparison[,c("change_ac","change_ub"):=list(held_ac-reuse_ac,held_ub-reuse_ub)]
write_precise(comparison,file.path(main,"ac_level_correction.tsv"))
print(comparison)
cat("Saved activity decile and normal-development comparisons in",main,"\n")
