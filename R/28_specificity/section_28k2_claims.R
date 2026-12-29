# 28_specificity/section_28k2_claims.R
# Do the same apparent losses survive corrections to the reference?
# Unit: a tail, a replicated call, a density class or a Hox statistic.
# Inputs: all 28e–i estimates, before correction and after rerunning.
# Outputs: tables/changes/ paired results, missing support, sign and
# range changes, and the effect on the written specificity comparisons.
# Working directory: research/R
# Rscript 28_specificity/section_28k2_claims.R

# With BAP1_PEAK_START=workbook, read the inclusive full peaks and
# keep the alternative results separately under 23_peak_coordinates.
source("23_peak_coordinates/full_peak_definition.R")
library(data.table)
setDTthreads(1L)
source("shared/precision.R")
root <- peak_result_dir("28_specificity","tables")
out <- file.path(root,"changes")
dir.create(out,showWarnings=FALSE)
contrast <- list(mask_fixed=c("local","fixed"),mask_redrawn=c("local","corrected"),
                 width=c("float32","width_only"),cre_filter=c("width_only","global"))
main <- c("universe","subset","tmin","cre","ref")
tail_key <- c(main,"rank","tail","direction")
density <- c("ref","set","decile")
result <- function(release,table) fread(file.path(root,release,table),na.strings=c("","NA"))

# 28k2.1  Follow the specific-loss statement through each release ----
# Negative means a larger loss among peaks than among quiet windows.
# The bounds span six overlapping splits. A range crossing zero means
# the direction depends on which dates entered the selection.
separate <- rbindlist(lapply(unique(unlist(contrast)),function(release) {
  x <- result(release,"summary/tails_summary.tsv")
  x <- x[universe=="me3" & tmin==10 & cre=="cre_excluded" & rank=="raw"]
  x[,release:=release]
  x[,range_sign:=fcase(diff_vs_quiet_max<0,"negative",diff_vs_quiet_min>0,"positive",default="mixed")]
  x
}))
loss <- separate[subset=="me3_no_active" & ref=="q01" & direction=="loss" & tail==.05]
print(loss[,.(release,n_selected,held,quiet_held,diff_vs_quiet,diff_vs_quiet_min,diff_vs_quiet_max,
              held_dates_beyond_quiet_of_12,range_sign)])
write_precise(separate,file.path(out,"primary_comparisons.tsv"))

# Pair without dropping lost density strata. Count missing support
# independently of the sign changes among jointly estimable effects.
# The comparison is at full precision with no minimum-effect cutoff.
paired_estimates <- function(old,new,keys,fields,table,out) {
  columns <- c(keys,fields)
  a <- old[,..columns]
  b <- new[,..columns]
  if (anyDuplicated(a,by=keys) || anyDuplicated(b,by=keys)) stop("Non-unique ",table," effect key")
  d <- merge(a,b,by=keys,all=TRUE,suffixes=c("_before","_after"))
  changes <- list()
  for (field in fields) {
    x <- d[[paste0(field,"_before")]]
    y <- d[[paste0(field,"_after")]]
    delta <- y-x
    finite <- is.finite(x) & is.finite(y)
    changed <- finite & x!=y
    direction <- finite & sign(x)!=sign(y)
    status <- xor(is.finite(x),is.finite(y))
    maximum <- if (any(finite)) max(abs(delta[finite])) else NA_real_
    row <- if (any(finite)) which.max(replace(abs(delta),!finite,-Inf)) else NA_integer_
    changes[[field]] <- data.table(table,field,rows=nrow(d),estimable=sum(finite),
             changed_support=sum(status),different=sum(changed),changed_sign=sum(direction),
             max_abs_difference=maximum,largest_row=row)
    d[,(paste0(field,"_delta")):=delta]
  }
  write_precise(d,file.path(out,paste0(table,".tsv.gz")))
  rbindlist(changes)
}

# 28k2.2  Test tails and their uncertainty under one modification at a time ----
# The first two releases hold either locations or the random-number
# generator fixed after correcting the chromosome error. In the earlier
# global study, separate width precision from the exclusion of Cre.
summary <- list()
for (label in names(contrast)) {
  versions <- contrast[[label]]
  full <- startsWith(label,"mask")
  path <- file.path(out,label)
  dir.create(path,showWarnings=FALSE)
  compare <- function(input,keys,fields,name) {
    x <- result(versions[1L],input)
    y <- result(versions[2L],input)
    paired_estimates(x,y,keys,fields,name,path)
  }
  key <- c(tail_key,"sel","held","null","weighting",if(!full)"draw")
  estimates <- list()
  estimates$selection <- compare("effects/selection_trace.tsv.gz",key,
      c("n_selected","ctrl_frag_share_held","insample_set_excess","held_set_excess",
        "held_excess_date1","held_excess_date2","cutoff","ties"),"selection")
  estimates$paired <- compare("summary/per_split.tsv.gz",c(tail_key,"sel","held"),
      c("diff_q","diff_q_d1","diff_q_d2","mass_vs_quiet","mass_vs_binom","n_beyond"),"pairs")
  estimates$main <- compare("summary/tails_summary.tsv",tail_key,
      c("n_selected","held","held_min","held_max","quiet_held","samewidth_held","binom_held",
        "diff_vs_quiet","diff_vs_quiet_min","diff_vs_quiet_max","mass_vs_quiet","mass_vs_binom",
        "held_dates_beyond_quiet_of_12"),"tails")
  estimates$band <- compare("summary/band_summary.tsv",c(main,"band","direction"),
      c("n_called","frac_peaks","null_frac","net_frac_peaks","net_frac_min","net_frac_max",
        "ctrl_frag_frac","null_ctrl_frag_frac","net_ctrl_frag_frac","net_ctrl_min","net_ctrl_max",
        "held_excess_called"),"bands")
  estimates$band_calls <- compare("effects/band_calls.tsv.gz",
      c(main,if(full)"band" else "draw","sel","held","direction"),
      c("n_called","net_frac_peaks","net_ctrl_frag_frac","held_set_excess_called"),"split_bands")
  estimates$thresholds <- compare("effects/band_thresholds.tsv.gz",
      c(main,if(full)"band" else "draw","sel","held","decile"),
      c("n_peaks","n_windows","eligible","low_select","high_select","low_held","high_held"),"thresholds")
  estimates$covariance <- compare("summary/crosspair_summary.tsv",c(main,"null","weighting"),
      c("cov","cov_min","cov_max","corr","var_A","sd_reproducible"),"covariance")
  if (full) {
    estimates$diffbind <- compare("summary/diffbind_heldout_summary.tsv",c("tmin","ref","rank","direction","null"),
      c("n_selected","held","held_min","held_max","insample","ctrl_share","precision","recall"),"diffbind")
    estimates$observed <- compare("effects/diffbind_insample_excess.tsv",c("ref","set","date"),
      c("n","set_excess"),"diffbind_observed")
    estimates$aggregates <- compare("sensitivity/aggregate_domains.tsv",c("ref","subset","date"),
      c("n","aggregate","median"),"aggregate")
    estimates$hox <- compare("sensitivity/hox_percentiles.tsv",c("ref","tmin","cluster"),
      c("mean_excess_4dates","pct_among_me3_peaks","n_peaks","pct_among_quiet_windows","n_windows"),"hox")
    estimates$abundance <- compare("sensitivity/tfilter_heldout_summary.tsv",c("ref","tail","T_definition"),
      c("n_peaks","peaks","quiet","diff","diff_min","diff_max"),"abundance")
    estimates$density <- compare("density/summary.tsv",c(density,"readable_bp_version"),
      c("n","held","held_min","held_max","supported_splits"),"density")
    estimates$split_density <- compare("density/density_strata.tsv",c(density,"sel","readable_bp_version"),
      c("n","held_set_excess","insample_set_excess"),"density_by_split")
  }
  summary[[label]] <- cbind(contrast=label,rbindlist(estimates))
}

# 28k2.3  A second density correction, using measured non-N bases ----
# Compare the historical denominator with the measured sequence width
# on each mask, then apply both corrections to the original panel.
for (release in c("local","fixed","corrected","combined")) {
  label <- paste0("density_",release)
  path <- file.path(out,label)
  dir.create(path,showWarnings=FALSE)
  pair <- if (release=="combined") c("local","corrected") else rep(release,2L)
  a <- result(pair[1L],"density/summary.tsv")[readable_bp_version=="original_nominal_bp"]
  b <- result(pair[2L],"density/summary.tsv")[readable_bp_version=="corrected_true_bp"]
  effects <- paired_estimates(a,b,density,c("n","held","held_min","held_max","supported_splits"),
                               "density",path)
  x <- result(pair[1L],"density/density_strata.tsv")[readable_bp_version=="original_nominal_bp"]
  y <- result(pair[2L],"density/density_strata.tsv")[readable_bp_version=="corrected_true_bp"]
  support <- paired_estimates(x,y,c(density,"sel"),c("n","held_set_excess","insample_set_excess"),
                               "density_by_split",path)
  summary[[label]] <- cbind(contrast=label,rbind(effects,support))
}
combined <- rbindlist(summary)
print(combined[table %in% c("tails","bands","density") &
                 field %in% c("diff_vs_quiet","held","net_ctrl_frag_frac")])
write_precise(combined,file.path(out,"estimate_changes.tsv"))
cat("Saved paired estimates, support and sign changes in",out,"\n")
