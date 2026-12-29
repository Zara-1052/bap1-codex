# 28_specificity/section_28e_heldout_changes.R
# Do the largest apparent losses at H3K27me3 domains persist on two
# other collection dates? Are they stronger than in quiet windows?
# Unit: a peak or comparison-window subset selected on a pair of dates.
# Inputs: 28d measured and simulated counts, 28a library denominators.
# Outputs: tables/*/effects/ all six splits, covariance, classification,
# density and eligibility results. The default compares every release.
# Working directory: research/R
# Rscript 28_specificity/section_28e_heldout_changes.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
source("28_specificity/relative_signal.R")
source("28_specificity/heldout_effects.R")
source("28_specificity/quiet_bands.R")
source("28_specificity/measure_tails.R")
root <- peak_result_dir("28_specificity","tables")
releases <- c("corrected","local","fixed","global","float32","width_only")
selected_release <- Sys.getenv("BAP1_QUIET_RELEASE")
if (nzchar(selected_release)) releases <- intersect(releases,strsplit(selected_release,",",fixed=TRUE)[[1L]])
stopifnot(length(releases)>0L)

# 28e.1  Work through the first nominal loss tail ----
# Use the first two dates only for ranking. T (the abundance filter)
# uses *all four* dates. Section 28h repeats it using only the first
# pair's coverage. A one-fragment pseudocount stabilizes the rankings,
# but the set contrast below uses the unmodified numerator.
example <- releases[1L]
dates <- readRDS(file.path(root,"pools",paste0(if(example=="fixed")"corrected" else example,"_dates.rds")))
peaks <- readRDS(file.path(root,example,"null/me3_peaks.rds"))
eligible <- peaks$T>=10 & !peaks$cre
observed <- region_scores(peaks[eligible],dates,"q01")
score <- rowMeans(observed$excess[,1:2])
cutoff <- weighted_thresholds(score,rep(1,length(score)),.05)
losses <- score<=cutoff
x <- set_change(observed,rep(1,length(losses)),losses,dates,example %in% c("global","float32","width_only"))
cat(example,sum(losses),"of",length(losses),"selected, mean log2 excess in training",mean(x[1:2]),
    "and held-out",mean(x[3:4]),"\n")

# 28e.2  Construct each eligible set once before varying the ranking ----
# Independent controls define the me3 universe. Ub consensus already
# depends on all dates. Its literal loss subset is deliberately retained
# as a biased benchmark. The local reference requires 20 kb of quiet.
for (release in releases) {
  directory <- file.path(root,release)
  null_dir <- file.path(directory,"null")
  out <- file.path(directory,"effects")
  dir.create(file.path(out,"membership"),recursive=TRUE,showWarnings=FALSE)
  dates <- readRDS(file.path(root,"pools",paste0(if(release=="fixed")"corrected" else release,"_dates.rds")))
  early <- release %in% c("global","float32","width_only")
  thresholds <- if (early) c(10,5,25) else c(10,25)
  references <- if (early) c("q01","q0") else c("q01","q0","local250","local1000")
  filters <- results <- list()
  for (family in c("me3","ub")) {
    u <- readRDS(file.path(null_dir,paste0(family,"_peaks.rds")))
    ctrl <- rowSums(date_matrices(u,dates)$ctrl)
    subsets <- if (family=="me3")
      list(me3_all=rep(TRUE,nrow(u)),me3_no_active=!u$active_overlap,me3_with_active=u$active_overlap) else
      list(ub_consensus=rep(TRUE,nrow(u)),ub_down_literal=u$set=="down")
    policies <- if (early || family=="ub") c("cre_excluded","cre_included") else "cre_excluded"
    for (reference in references) {
      names <- c("primary","samewidth","binomial")
      comparison <- setNames(lapply(names,function(name)reference_table(null_dir,family,reference,name)),names)
      for (minimum in thresholds) for (policy in policies) for (name in names(subsets)) {
        initial <- subsets[[name]]
        include <- initial & u$T>=minimum
        if (policy=="cre_excluded") include <- include & !u$cre
        keep <- include & supported_table(u,dates,reference)
        tag <- data.table(universe=family,subset=name,tmin=minimum,cre=policy)
        key <- paste(family,name,minimum,policy,reference,sep="_")
        filters[[key]] <- cbind(tag,ref=reference,n_subset=sum(initial),n_pass=sum(keep),
               ctrl_frags_subset=sum(ctrl[initial]),ctrl_frags_pass=sum(ctrl[keep]))

        # 28e.3  Compare all six held-out tests and reciprocal thresholds ----
        # Compare a raw rank to the approximate count-variance statistic,
        # then require strict 5% or 95% exceedances on both halves. The
        # measured quiet sample also has an abundance-matched variant.
        result <- measure_tails(u,comparison,tag,keep,dates,reference,early,trace=TRUE)
        saveRDS(result$membership,file.path(out,"membership",paste0(key,".rds")))
        result$membership <- NULL
        results[[key]] <- result
        cat(format(Sys.time()),key,sum(keep),"peaks and",nrow(result$tails),"tail estimates\n")
      }
      rm(comparison)
      gc(verbose=FALSE)
    }
  }
  # 28e.4  Preserve the historical columns and the new selection trace ----
  support <- rbindlist(filters)
  if (early) {
    support <- unique(support[,!"ref"])
    setnames(support,"n_subset","n_peaks_subset")
  }
  write_precise(support,file.path(out,"filters.tsv"))
  columns <- c(tails="heldout_tails",crosspair="crosspair_cov",bands="band_calls",
               thresholds="band_thresholds",size="null_eligibility")
  if(!early) columns <- c(columns,density="density_strata")
  for (key in names(columns)) {
    table <- rbindlist(lapply(results,"[[",key),use.names=TRUE,fill=TRUE)
    if (key=="tails") {
      write_precise(table,file.path(out,"selection_trace.tsv.gz"))
      table[,c("cutoff","ties"):=NULL]
    }
    write_precise(table,file.path(out,paste0(columns[key],".tsv.gz")))
  }
  print(support[subset=="me3_no_active" & tmin==10])
  cat("Saved",release,"selection, held-out changes and uncertainty controls in",out,"\n")
}
