# 23_active_domains/section_23g_run_models.R
# Does the gain persist when active segments are combined into longer
# runs and the baseline adjustment is allowed to curve?
# Unit: a constant-overlay active run in a numbered adult H3K27me3 pair.
# Inputs: 23f alternative units and independent counts.
# Outputs: tables/runs/v_*.tsv and earlier results in runs/historical.
# Working directory: research/R
# Rscript 23_active_domains/section_23g_run_models.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("22_ubiquitin/bin_annotations.R")
source("23_active_domains/segment_profiles.R")
source("23_active_domains/segment_balance.R")
source("23_active_domains/run_models.R")
out <- file.path(peak_result_dir("23_active_domains","tables"),"runs")
dir.create(file.path(out,"historical"),showWarnings=FALSE)
u <- readRDS(file.path(out,"units.rds"))
setDT(u)
meta <- fread(file.path(out,"libraries.tsv"),colClasses=list(character="date"))
meta[,pair_id:=number]
active <- which(u$kind=="active_run")
stopifnot(all(u$lab[active]==4L))
formats <- list(ac_chg5=c(ac_chg=5L),ac_chg5_aclvl3=c(ac_chg=5L,ac_lvl=3L),
                ac_chg5_aclvl3_ublvl3=c(ac_chg=5L,ac_lvl=3L,ub_lvl=3L),
                full5x3x3x3x3=c(ac_chg=5L,ac_lvl=3L,ub_lvl=3L,width=3L,me3_p12=3L),
                nonac_ublvl3_width3_me3p12_3_me3adult3=c(ub_lvl=3L,width=3L,me3_p12=3L,me3_adult_other=3L))
converse <- list(ub_chg5=c(ub_chg=5L),
                 ub_chg5_ublvl3_aclvl3_width3=c(ub_chg=5L,ub_lvl=3L,ac_lvl=3L,width=3L),
                 ub_chg5_ublvl3_aclvl3_width3_me3p12_3=c(ub_chg=5L,ub_lvl=3L,ac_lvl=3L,width=3L,me3_p12=3L))
calls <- c("ov_up","ov_down","ov_inv")
covariates <- c("ac_lvl","ub_lvl","width","me3_p12","me3_adult_other")
models <- list(
  "indicators_only"=list(calls,character()),
  "indicators+splines(ac_lvl,ac_chg,ub_lvl,width,me3)"=list(calls,append(covariates,"ac_chg",after=1L)),
  "indicators+splines(no ac)"=list(calls,covariates[-1L]),
  "ub_chg+ac_chg linear+splines(ac_lvl,ub_lvl,width,me3)"=list(c("ub_chg","ac_chg"),covariates),
  "ub_chg linear+splines(ac_lvl,ub_lvl,width,me3)"=list("ub_chg",covariates),
  "ac_chg linear+splines(ac_lvl,ub_lvl,width,me3)"=list("ac_chg",covariates))

# 23g.1  Swap only the P12 input release ----
# The alternative reviewer used one fragment at mean depth, a different
# offset from 23a. Keep this distinction in both versions.
for (earlier in c(FALSE,TRUE)) {
  destination <- if (earlier) file.path(out,"historical") else out
  counts <- vapply(meta$library,function(name) {
    z <- readRDS(file.path(out,"counts",paste0(name,".rds")))
    if (earlier && !is.null(z$half)) z$half$counts else z$full$counts
  },integer(nrow(u)))
  depth <- colSums(counts)
  raw <- classes <- adjusted <- coefficients <- reverse <- list()
  for (p in 1:4) {
    pair <- paired_ids(meta,p)
    measurements <- run_features(u,counts,depth,meta,p)
    d <- measurements[active]
    saveRDS(d,file.path(destination,paste0("run_pair",p,".rds")))
    gain <- which(d$ovl==1L)
    none <- which(d$ovl==0L)
    invariant <- which(d$ovl==3L)
    E_up <- pair_response(d,gain)
    E_none <- pair_response(d,none)
    E_inv <- pair_response(d,invariant)
    # Withhold any run overlapping the three Cre-associated intervals.
    excluded <- with(d,(chrom==8L & b1*50 > 30000000 & b0*50 < 43000000) |
                       (chrom==8L & b1*50 > 49660000 & b0*50 < 49835000) |
                       (chrom==6L & b1*50 > 64725000 & b0*50 < 64735000))
    clean_gain <- pair_response(d,gain[!excluded[gain]])
    raw[[p]] <- data.table(pair=p,date=pair$date,ctrl=pair$ctrl,mut=pair$mut,
      N_ctrl=depth[pair$ctrl],N_mut=depth[pair$mut],E_up,E_none,E_inv,
      excess_none=E_up-E_none,excess_inv=E_up-E_inv,
      excess_none_noCre=clean_gain-pair_response(d,none[!excluded[none]]),
      excess_inv_noCre=clean_gain-pair_response(d,invariant[!excluded[invariant]]))
    print(raw[[p]])

    # 23g.2  Compare the active result with pooled non-active cells ----
    ac_controls <- assay_ids(meta,"H3K27ac","adult","ctrl",pair$date)
    ac_mutants <- assay_ids(meta,"H3K27ac","adult","mut",pair$date)
    for (lab in 0:6) {
      for (o in c(1L,0L,3L)) {
        idx <- which(u$lab==lab & u$ovl==o)
        base <- mean(colSums(counts[idx,ac_controls,drop=FALSE])/depth[ac_controls])
        mutant <- mean(colSums(counts[idx,ac_mutants,drop=FALSE])/depth[ac_mutants])
        bins <- sum(u$n_bins[idx])
        classes[[paste(p,lab,o)]] <- data.table(pair=p,cls=class_names[lab+1L],overlay=overlay_names[o+1L],
               bp=bins*50,me3_E=pair_response(measurements,idx),ac_ctrl_enrich_log2=log2(base/(bins/sum(u$n_bins))),
               ac_chg_aggregate=log2(mutant/base))
      }
    }
    # 23g.3  Standardize comparator counts to the shared strata ----
    # A run outside matched support contributes to neither estimate.
    for (label in c("none","invariant")) {
      comparator <- if (label=="none") none else invariant
      for (spec in names(formats)) {
        estimate <- stratified_response(d,gain,comparator,formats[[spec]])
        adjusted[[paste(p,label,spec)]] <- cbind(pair=p,comparator=label,spec=spec,estimate)
      }
    }
    for (name in names(models)) {
      test <- spline_response(d,models[[name]][[1]],models[[name]][[2]])
      coefficients[[paste(p,name)]] <- cbind(pair=p,model=name,test)
    }
    # Match on ub instead and ask whether ac loss still discriminates
    # higher H3K27me3 gains within the same overlay.
    groups <- list(all_active=rep(TRUE,nrow(d)),invariant=d$ovl==3L,none=d$ovl==0L,up=d$ovl==1L)
    for (name in names(groups)) {
      treated <- which(groups[[name]] & d$ac_chg<=-.5)
      control <- which(groups[[name]] & abs(d$ac_chg)<=.2)
      unadjusted <- pair_response(d,treated)-pair_response(d,control)
      for (spec in names(converse)) {
        estimate <- stratified_response(d,treated,control,converse[[spec]])
        reverse[[paste(p,name,spec)]] <- cbind(pair=p,group=name,spec=spec,estimate,
                 excess_raw=unadjusted,n_t=length(treated),n_c=length(control),bp_t=sum(d$n_bins[treated])*50)
      }
    }
  }
  for (name in c("raw","classes","strat","glm","converse")) {
    result <- switch(name,raw=raw,classes=classes,strat=adjusted,glm=coefficients,converse=reverse)
    write_precise(rbindlist(result),file.path(destination,paste0("v_",name,".tsv")))
  }
  print(rbindlist(reverse)[,.(avg=mean(excess),low=min(excess),high=max(excess)),by=.(group,spec)])
}
cat("Saved independent units and nonlinear models in",out,"\n")
