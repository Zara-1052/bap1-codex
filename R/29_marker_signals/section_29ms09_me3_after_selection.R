# 29_marker_signals/section_29ms09_me3_after_selection.R
# How much does the age-specific H3K27me3 response vary between the H3K27me1 extremes?
# Unit    one H3K27me1 score and matching model, read out in P12 and adult H3K27me3 libraries
# Inputs  29ms08 averaged weights and 29ms05 measured H3K27me3 profiles
# Outputs 29_marker_signals/tables/ me1 effects and individual library values on both measurement scales
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms09_me3_after_selection.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/independent_halves.R")
d <- marker_profiles()
keys <- c("source","mode","score","match")

# 29ms09.1  Reuse the marker-specific count policy in both outcomes ----
# An adult control adjustment consumes two of four control samples.
# Estimate the adult effect only on the other two controls and their
# corresponding mutants. P12 uses all four pairs.
for (label in forecast_sources) {
  prefix <- forecast_prefix(label)
  weights <- fread(paste0(prefix,"weights.tsv.gz"))
  results <- samples <- list()
  for (policy in forecast_modes) {
    panels <- outcome_panels(policy)
    groups <- split(weights[mode==policy],by=keys,sorted=FALSE)
    for (x in groups) {
      stopifnot(identical(x$landmark,d$landmark))
      key <- x[1L,..keys]
      w <- as.matrix(x[,.(high,low)])
      answer <- readout_by_age(d,panels,key$match,w)
      results[[length(results)+1L]] <- cbind(key,answer$effects)
      samples[[length(samples)+1L]] <- cbind(key,answer$samples)
    }
  }

  # 29ms09.2  Keep the untransformed and log-scale summaries distinct ----
  # The upper and lower sample columns are raw CPM even when
  # contrast is a mean log difference with an offset of 0.25 CPM.
  effects <- rbindlist(results)
  print(effects[mode=="map30" & statistic=="ratio",.(score,match,early,adult,interaction,low,high)])
  write_precise(effects,paste0(prefix,"effects.tsv"))
  write_precise(rbindlist(samples),paste0(prefix,"libs.tsv.gz"))
  cat(label,nrow(effects),"cross-age estimates at",prefix,"\n")
}
