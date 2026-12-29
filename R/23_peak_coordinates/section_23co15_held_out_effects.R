# 23_peak_coordinates/section_23co15_held_out_effects.R
# Which apparent losses move relative to the quiet or binomial comparison?
# Unit    one ranked tail or replicated band averaged over six overlapping pairs of dates
# Inputs  28e–g estimates, including all six releases and the independent DiffBind-sized selections
# Outputs peak and quiet differences, changes in direction, dates and release-specific secondary outcomes
# From research/R in mariner_env run
# Rscript 23_peak_coordinates/section_23co15_held_out_effects.R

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
base <- c("universe","subset","tmin","cre","ref")
key <- c(base,"rank","tail","direction")
band <- c(base,"band","direction")
primary <- c("held","quiet_held","binom_held","samewidth_held","diff_vs_quiet",
             "diff_vs_quiet_min","diff_vs_quiet_max","held_dates_beyond_quiet_of_12")

# 23co15.1  Hold all but the coordinate convention fixed ----
# Compare a held-out peak change to the corresponding quiet change.
# A negative result in the loss tail means more loss in peaks.
# Keep date-split ranges separate from the six-split average.
compare_release <- function(version,path,ids,fields) {
  a <- fread(file.path(original,version,path))
  b <- fread(file.path(revised,version,path))
  measurement_changes(a,b,ids,fields)
}
focus <- compare_release("corrected","summary/tails_summary.tsv",key,primary)
print(focus[subset=="me3_no_active" & tmin==10 & rank=="raw" & tail==.05 &
              direction=="loss" & ref %in% c("q01","local250") & measure=="diff_vs_quiet"])
print(focus[measure=="diff_vs_quiet" & changed_sign==TRUE])

# 23co15.2  Separate physical peaks, resampled controls and threshold effects ----
# For bands use the excess of the control-fragment fraction above
# expectation in the matched reference. This is a fraction of signal,
# unlike the log2 pooled change reported for ranked tails.
tails <- calls <- split <- consistency <- list()
for (version in releases) {
  tails[[version]] <- compare_release(version,"summary/tails_summary.tsv",key,primary)
  calls[[version]] <- compare_release(version,"summary/band_summary.tsv",band,
    c("n_called","frac_peaks","null_frac","ctrl_frag_frac","null_ctrl_frag_frac",
      "net_ctrl_frag_frac","net_ctrl_min","net_ctrl_max","held_excess_called"))
  split[[version]] <- compare_release(version,"summary/per_split.tsv.gz",c(key,"sel","held"),
                          c("diff_q","diff_q_d1","diff_q_d2","mass_vs_quiet","mass_vs_binom","n_beyond"))
  consistency[[version]] <- compare_release(version,"summary/crosspair_summary.tsv",
                        c(base,"null","weighting"),c("cov","corr","sd_reproducible"))
}
effect <- rbindlist(tails,idcol="release")
fraction <- rbindlist(calls,idcol="release")
print(effect[measure=="diff_vs_quiet",.(tail_tests=.N,changed=sum(change!=0),
      signs=sum(changed_sign),max_abs=max(abs(change))),by=.(release,universe)])
print(fraction[measure=="net_ctrl_frag_frac",.(band_tests=.N,changed=sum(change!=0),
      signs=sum(changed_sign),max_abs=max(abs(change))),by=.(release,universe)])
write_precise(effect,file.path(summary_dir,"specificity_tails.tsv.gz"))
write_precise(fraction,file.path(summary_dir,"specificity_bands.tsv.gz"))
write_precise(rbindlist(split,idcol="release"),file.path(summary_dir,"specificity_splits.tsv.gz"))
write_precise(rbindlist(consistency,idcol="release"),file.path(summary_dir,"specificity_covariance.tsv.gz"))

# 23co15.3  Compare held-out tests with a tail fraction set by the worksheet ----
# The fraction itself can move after the abundance screen. Match by
# screen, reference and direction. Preserve different fractions as a
# result. The earlier analysis prints them under a different name.
sized <- observed <- list()
for (version in c("global","local","fixed","corrected")) {
  ids <- c("tmin","null","ref","rank","direction","sel","held")
  field <- if (version=="global") "frac" else "tail"
  tmp <- compare_release(version,"effects/diffbind_cutoffs.tsv",ids,
         c(field,"n_universe","n_selected","held_set_excess","cutoff","ties"))
  tmp[measure==field,measure:="fraction"]
  sized[[version]] <- tmp
  observed[[version]] <- compare_release(version,"effects/diffbind_insample_excess.tsv",
                              c("ref","set","date"),c("n","set_excess"))
}
predict <- rbindlist(sized,idcol="release")
print(predict[measure=="held_set_excess",.(tests=.N,changed_direction=sum(changed_sign),
       max_abs=max(abs(change))),by=.(release,null)])
write_precise(predict,file.path(summary_dir,"specificity_call_fraction.tsv.gz"))
write_precise(rbindlist(observed,idcol="release"),file.path(summary_dir,"specificity_observed.tsv"))
cat("Saved all six releases and call-sized contrasts in",summary_dir,"\n")
