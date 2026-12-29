# 23_active_domains/section_23h_crosschecks.R
# How much of the difference between the two reviews comes from the units,
# from the matching estimator, or from restricting the population?
# Unit: one active segment from 23a or an alternative run from 23f.
# Inputs: 23a and 23g measured profiles, independent counts from 23f.
# Outputs: tables/runs/v_{crosscheck,extra}.tsv and earlier counterparts.
# Working directory: research/R
# Rscript 23_active_domains/section_23h_crosschecks.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("23_active_domains/segment_profiles.R")
source("23_active_domains/segment_balance.R")
source("23_active_domains/run_models.R")
out <- file.path(peak_result_dir("23_active_domains","tables"),"runs")
meta <- fread(file.path(out,"libraries.tsv"),colClasses=list(character="date"))
u <- readRDS(file.path(out,"units.rds"))
setDT(u)
specifications <- list(ac_chg5=c(ac_chg=5L),full5x3x3x3x3=c(ac_chg=5L,ac_lvl=3L,ub_lvl=3L,
                                                           width=3L,me3_p12=3L))
converse <- list(ub_chg5=c(ub_chg=5L),
     ub_chg5_ublvl3_aclvl3_width3_me3p12_3=c(ub_chg=5L,ub_lvl=3L,ac_lvl=3L,width=3L,me3_p12=3L),
     ub_chg10_ublvl3_aclvl3=c(ub_chg=10L,ub_lvl=3L,ac_lvl=3L))
baseline <- c("width","ac_lvl","ub_lvl","me3_p12","me3_adult_other")
part_a <- "a_auditor_segments_verifier_strat"
part_b <- "b_verifier_units_verifier_ebal"

# 23h.1  Combine a different partition with the original estimator ----
# Switch the units and estimator independently, preserving the original
# review's choice of pseudocount and covariates in each case.
for (earlier in c(FALSE,TRUE)) {
  destination <- if (earlier) file.path(out,"historical") else out
  arm_a <- arm_b <- checks <- list()
  for (p in 1:4) {
    original <- read_pair(p,historical=earlier)
    setnames(original,c("ac_change","ac_ctrl","ub_ctrl","ub_change","log2_width","me3_ctrl_p12"),
             c("ac_chg","ac_lvl","ub_lvl","ub_chg","width","me3_p12"))
    runs <- readRDS(file.path(destination,paste0("run_pair",p,".rds")))
    setDT(runs)
    for (label in c("none","invariant")) {
      code <- ifelse(label=="none",0L,3L)
      contrast <- paste0("up-vs-",label)
      gain <- which(original$ovl==1L)
      other <- which(original$ovl==code)
      raw <- pair_response(original,gain)-pair_response(original,other)
      for (key in names(specifications)) {
        fit <- stratified_response(original,gain,other,specifications[[key]])
        arm_a[[paste(p,label,key)]] <- data.table(part=part_a,pair=p,contrast,spec=key,raw,adj=fit$excess,kept=fit$kept)
        # Repeat only where the control H3K27ac peak bit is present.
        ai <- gain[original$acbit[gain]==1L]
        bi <- other[original$acbit[other]==1L]
        restricted <- stratified_response(original,ai,bi,specifications[[key]])
        checks[[paste(p,label,key)]] <- data.table(check=paste0("acpeak_up_vs_",label,"_",key),pair=p,
            raw=pair_response(original,ai)-pair_response(original,bi),value=restricted$excess,
            kept=restricted$kept,ess=restricted$ess_comp)
      }
      estimated <- run_entropy(runs,which(runs$ovl==1L),which(runs$ovl==code),c(baseline,"ac_chg"))
      arm_b[[paste(p,label)]] <- cbind(part=part_b,pair=p,contrast=contrast,spec="ebal_m1m2",estimated)
    }
    for (label in c("all_active","invariant")) {
      contrast <- paste0("converse:",label)
      for (version in c("segments","runs")) {
        data <- if (version=="segments") original else runs
        eligible <- label=="all_active" | data$ovl==3L
        treated <- which(eligible & data$ac_chg<=-.5)
        control <- which(eligible & abs(data$ac_chg)<=.2)
        if (version=="segments") {
          raw <- pair_response(data,treated)-pair_response(data,control)
          for (spec in names(converse)) {
            fit <- stratified_response(data,treated,control,converse[[spec]])
            arm_a[[paste(p,label,spec)]] <- data.table(part=part_a,pair=p,contrast,spec,raw,adj=fit$excess,kept=fit$kept)
          }
        } else {
          fit <- run_entropy(data,treated,control,c(baseline,"ub_chg"))
          fit[,ub_chg_comp:=NULL]
          arm_b[[paste(p,"converse",label)]] <- cbind(part=part_b,pair=p,contrast=contrast,spec="ebal_m1m2",fit)
        }
      }
    }
    # 23h.2  Look at whole elements rather than overlay fragments ----
    setorder(runs,chrom,b0)
    runs[, element:=cumsum(chrom!=shift(chrom,fill=-1L) | b0!=shift(b1,fill=-1L))-1L]
    whole <- runs[,.(up=any(ovl==1L),anycall=any(ovl>0L),m=sum(mut),c=sum(ctrl)),by=element]
    effect <- function(x)share_response(x$m,x$c,runs$depth_mut[1L],runs$depth_ctrl[1L])
    checks[[paste(p,"whole")]] <- data.table(check="element_level",pair=p,n_up=sum(whole$up),
             n_none=sum(!whole$anycall),value=effect(whole[up==TRUE])-effect(whole[anycall==FALSE]))
  }

  # 23h.3  Split reliability over disjoint control and mutant dates ----
  counts <- vapply(meta$library,function(id)
    readRDS(file.path(out,"counts",paste0(id,".rds")))$full$counts,integer(nrow(u)))
  depth <- colSums(counts)
  active <- u$kind=="active_run"
  by_date <- list(H2AK119ub=list(c("2023-09-27","2024-01-03"),c("2024-07-25","2025-05-14")),
                  H3K27ac=list(c("2024-01-03","2025-04-01"),"2024-08-12"))
  for (assay in names(by_date)) {
    effects <- lapply(by_date[[assay]],function(days)
      run_shift(counts,depth,assay_ids(meta,assay,"adult","mut",include=days),
                assay_ids(meta,assay,"adult","ctrl",include=days))[active])
    for (rule in c("unweighted","territory")) {
      w <- if (rule=="territory") u$n_bins[active] else rep(1,sum(active))
      a <- effects[[1]]-weighted.mean(effects[[1]],w)
      b <- effects[[2]]-weighted.mean(effects[[2]],w)
      r <- sum(w*a*b)/sqrt(sum(w*a^2)*sum(w*b^2))
      checks[[paste(assay,rule)]] <- data.table(check=paste("reliability",assay,rule,sep="_"),pair=0L,value=r)
    }
  }
  both <- rbindlist(c(arm_a,arm_b),fill=TRUE)
  print(both[,.(raw=mean(raw),adjusted=mean(adj),kept=mean(kept)),by=.(part,contrast,spec)])
  write_precise(both,file.path(destination,"v_crosscheck.tsv"))
  write_precise(rbindlist(checks,fill=TRUE),file.path(destination,"v_extra.tsv"))
}
cat("Saved estimator and analysis-unit comparisons in",out,"\n")
