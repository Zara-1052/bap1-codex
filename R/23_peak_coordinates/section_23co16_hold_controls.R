# 23_peak_coordinates/section_23co16_hold_controls.R
# Did a different quiet draw or a different peak count move the contrast across zero?
# Unit    one H2AK119ub consensus test or literal loss set on one pair of dates
# Inputs  revised 28d peak counts and original-coordinate 28d quiet control positions in each release
# Outputs a fixed-control reanalysis of every H2AK119ub tail, split and replicated band
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co16_hold_controls.R

library(data.table)
setDTthreads(1L)
source("shared/precision.R")
out <- "23_peak_coordinates/tables"
summary_dir <- file.path(out,"differences")
dir.create(summary_dir,showWarnings=FALSE,recursive=TRUE)
source("23_peak_coordinates/paired_measurements.R")
study <- "28_specificity"
original <- file.path(study,"tables")
revised <- file.path(out,study)
releases <- c("float32","width_only","global","local","fixed","corrected")
source("28_specificity/relative_signal.R")
source("28_specificity/heldout_effects.R")
source("28_specificity/quiet_bands.R")
source("28_specificity/measure_tails.R")
destination <- file.path(summary_dir,"specificity_fixed_controls")
dir.create(destination,recursive=TRUE,showWarnings=FALSE)
requested <- Sys.getenv("BAP1_QUIET_RELEASE")
if (nzchar(requested)) releases <- intersect(releases,strsplit(requested,",",fixed=TRUE)[[1L]])
stopifnot(length(releases)>0L)

# 23co16.1  Keep the old quiet windows at their measured positions ----
# Changing peak width slightly changes the global matching ratio and
# the random placement sequence. Reuse the original controls here even
# when their width would now differ. Recompute the abundance weights
# and eligibility using revised peaks. This isolates the resampling step.
test_heldout <- function(peaks,quiet,dates,keep,description,reference,early) {
  ids <- which(keep)
  retained <- keep[quiet$peak+1L] & quiet$T>=description$tmin &
              supported_table(quiet,dates,reference)
  if (early) retained <- retained & !quiet$cre
  if (sum(retained)<200) stop("Too few comparable quiet windows")
  p <- region_scores(peaks[ids],dates,reference)
  q <- region_scores(quiet[retained],dates,reference)
  weights <- match_depth(p$abundance,q$abundance)
  observed <- tail_summary(p,rep(1,length(ids)),dates,reference,early,trace=TRUE)
  control <- tail_summary(q,weights$weights,dates,reference,early,trace=TRUE)
  repeated <- replicated_calls(p,q,weights$weights,dates,early)
  support <- list(rows=ids,quiet_rows=which(retained),weights=weights,
           peak_members=observed$positions,quiet_members=control$positions,band=repeated$positions)
  w <- control$summary
  z <- observed$summary
  identity <- c("rank","tail","direction","sel","held")
  stopifnot(identical(as.data.frame(z[,..identity]),as.data.frame(w[,..identity])))
  paired <- z[,.(rank,tail,direction,sel,held,n_selected,held_peaks=held_set_excess)]
  paired[,held_quiet:=w$held_set_excess]
  paired[,effect:=held_peaks-held_quiet]
  list(contrast=cbind(description,paired),bands=cbind(description,repeated$rows),
       cutoffs=cbind(description,repeated$cutoffs),members=support)
}

# 23co16.2  Use the corrected 50 bp exclusion with a local comparator ----
# The literal loss set reuses a call made using all dates. It is a
# sensitivity comparison and the held-out evaluation cannot undo this
# initial selection. A negative difference means more loss than quiet.
file <- "corrected/null"
x <- readRDS(file.path(revised,file,"ub_peaks.rds"))
y <- readRDS(file.path(original,file,"ub_q01_primary.rds"))
date_info <- readRDS(file.path(revised,"pools/corrected_dates.rds"))
choice <- !x$cre & x$set=="down" & x$T>=10 & supported_table(x,date_info,"local250")
example <- test_heldout(x,y,date_info,choice,data.table(subset="ub_down_literal",tmin=10,
                     cre="cre_excluded",ref="local250"),"local250",FALSE)
print(example$contrast[rank=="raw" & tail==.2 & direction=="loss"])

# 23co16.3  Repeat under each screen and reference choice ----
# Preserve the six date assignments. The float32 and width-only
# reconstructions plus the third run use the earlier global estimator.
for (release in releases) {
  folder <- file.path(destination,release)
  dir.create(file.path(folder,"members"),recursive=TRUE,showWarnings=FALSE)
  base <- if (release=="fixed") "corrected" else release
  dates <- readRDS(file.path(revised,"pools",paste0(base,"_dates.rds")))
  peaks <- readRDS(file.path(revised,release,"null/ub_peaks.rds"))
  early <- release %in% c("float32","width_only","global")
  refs <- if (early) c("q01","q0") else c("q01","q0","local250","local1000")
  thresholds <- if (early) c(10,5,25) else c(10,25)
  results <- list()
  for (reference in refs) {
    q <- reference_table(file.path(original,release,"null"),"ub",reference,"primary")
    for (minimum in thresholds) for (cre_rule in c("cre_excluded","cre_included")) {
      for (population in c("ub_consensus","ub_down_literal")) {
        keep <- peaks$T>=minimum & supported_table(peaks,dates,reference)
        if (cre_rule=="cre_excluded") keep <- keep & !peaks$cre
        if (population=="ub_down_literal") keep <- keep & peaks$set=="down"
        spec <- data.table(subset=population,tmin=minimum,cre=cre_rule,ref=reference)
        key <- paste(population,minimum,cre_rule,reference,sep="_")
        fit <- test_heldout(peaks,q,dates,keep,spec,reference,early)
        saveRDS(fit$members,file.path(folder,"members",paste0(key,".rds")))
        fit$members <- NULL
        results[[key]] <- fit
      }
    }
    cat(release,reference,length(results),"fixed-control tests completed.\n")
  }
  effects <- rbindlist(lapply(results,"[[","contrast"))
  calls <- rbindlist(lapply(results,"[[","bands"))
  thresholds <- rbindlist(lapply(results,"[[","cutoffs"))
  write_precise(effects,file.path(folder,"per_split.tsv.gz"))
  write_precise(calls,file.path(folder,"bands.tsv.gz"))
  write_precise(thresholds,file.path(folder,"cutoffs.tsv.gz"))

  # 23co16.4  Attribute shifts with and without updated random locations ----
  # The difference between the two revised analyses is the contribution
  # of resampling at the altered widths. It is specific to these draws.
  compare <- function(name,keys,field,intermediate) {
    before <- fread(file.path(original,release,"summary",paste0(name,".tsv")))[universe=="ub"]
    after <- fread(file.path(revised,release,"summary",paste0(name,".tsv")))[universe=="ub"]
    if (name=="band_summary") {
      before <- before[band=="primary"]
      after <- after[band=="primary"]
    }
    d <- measurement_changes(before,after,keys,field)
    index <- intermediate[d,on=keys,which=TRUE]
    stopifnot(!anyNA(index),!anyDuplicated(index),nrow(intermediate)==nrow(d))
    d[,fixed:=intermediate$value[index]]
    d[,change_at_fixed_controls:=fixed-as_read]
    d[,additional_change_on_redraw:=workbook-fixed]
    d[,fixed_sign_changed:=sign(fixed)!=sign(as_read)]
    d[,redraw_sign_changed:=sign(workbook)!=sign(fixed)]
    d
  }
  base_key <- c("subset","tmin","cre","ref","direction")
  tail_key <- c(base_key,"rank","tail")
  estimates <- effects[,.(value=mean(effect)),by=tail_key]
  contrasts <- compare("tails_summary",tail_key,"diff_vs_quiet",estimates)
  band_result <- calls[,.(value=mean(net_ctrl_frag_frac)),by=base_key]
  band <- compare("band_summary",base_key,"net_ctrl_frag_frac",band_result)
  print(contrasts[changed_sign==TRUE | fixed_sign_changed==TRUE])
  write_precise(contrasts,file.path(folder,"tail_changes.tsv"))
  write_precise(band,file.path(folder,"band_changes.tsv"))
  cat("Saved fixed-draw estimates and selections in",folder,"\n")
}
