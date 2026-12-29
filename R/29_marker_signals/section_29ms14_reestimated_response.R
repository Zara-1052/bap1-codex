# 29_marker_signals/section_29ms14_reestimated_response.R
# Does the H3K27me3 contrast persist after matching visibility and individual activity profiles?
# Unit    one adjusted center or flank contrast within a H3K27me3 library, then the age interaction
# Inputs  29ms13 weight tables, 29ms05 center and 29s05 side H3K27me3 templates
# Outputs 29_marker_signals/tables/ condition_counts estimates, changes relative to the original and library measurements
# From research/R in mariner_env run
# Rscript 29_marker_signals/section_29ms14_reestimated_response.R

library(data.table)
setDTthreads(1L)
source("29_marker_signals/count_balance.R")
d <- marker_profiles()
flanks <- side_key()
center_panels <- setNames(lapply(forecast_modes,outcome_panels),forecast_modes)
flank_panels <- setNames(lapply(forecast_modes,me3_panel,d=flanks),forecast_modes)
workers <- as.integer(Sys.getenv("BAP1_WORKERS","1"))

# 29ms14.1  Use the same library and chromosome in each direct comparison ----
# A summit contributes just one row. For an oriented contrast,
# stack left then right. Exchange the two assignment columns for
# the right half. This gives the opposite flank the opposing mass.
assay_data <- function(mode,band) {
  if (band=="center") {
    x <- center_panels[[mode]]
    signal <- cbind(x$early$rate,x$adult$rate)
  } else {
    x <- flank_panels[[mode]]$values[[band]]
    signal <- rbind(x$left,x$right)
  }
  stopifnot(ncol(signal)==16L,!anyDuplicated(colnames(signal)))
  signal
}
evaluate_adjustments <- function(band,weights) {
  center <- band=="center"
  sites <- if (center) d else flanks
  chromosome <- if (center) sites$chrom else rep(sites$chrom,2L)
  draw <- resample_sides(chromosome)
  w <- weights[region==band]
  models <- unique(w$adjust)
  stopifnot(models[1L]=="original")
  effects <- libraries <- list()
  for (mode in forecast_modes) {
    y <- assay_data(mode,band)
    stopifnot(nrow(y)==length(chromosome))
    for (scale in c("ratio","meanlog")) for (name in models) {
      x <- w[adjust==name]
      stopifnot(identical(x$landmark,sites$landmark))
      mass <- as.matrix(x[,.(first,second)])
      if (!center) mass <- rbind(mass,mass[,2:1])
      outcome <- between_contrast(y,mass,draw,scale,pseudo=.25)
      if (name=="original") initial <- outcome
      key <- data.table(region=band,adjust=name,mode=mode,summary=scale)
      libraries[[length(libraries)+1L]] <- cbind(key,data.table(library=colnames(y),
           condition=rep(rep(c("ctrl","mut"),each=4L),2L),age=rep(c("P12","adult"),each=8L),
           rep=rep(1:4,4L),high=colSums(mass[,1L]*y),low=colSums(mass[,2L]*y),
           contrast=outcome$point))

      # 29ms14.2  Hold selection fixed within a model when resampling ----
      # A difference between adjustments uses matched sample values
      # and matched chromosome draws before either interval calculation.
      versions <- if (name=="original") "absolute" else c("absolute","minus_original")
      for (comparison in versions) {
        values <- outcome$point
        samples <- outcome$sampled
        if (comparison=="minus_original") {
          values <- values-initial$point
          samples <- samples-initial$sampled
        }
        estimate <- age_effect(values[1:8],values[9:16])
        genomic <- side_age_limits(samples,9:16)
        effects[[length(effects)+1L]] <- cbind(key,comparison=comparison,estimate,genomic)
      }
    }
  }
  profiles <- rbindlist(libraries)
  setnames(profiles,"library","key")
  list(libraries=profiles,effects=rbindlist(effects))
}
for (stage in names(count_stages)) {
  prefix <- count_prefix(stage)
  weights <- fread(paste0(prefix,"weights.tsv.gz"))
  result <- parallel::mclapply(c("center",bands),evaluate_adjustments,weights=weights,mc.cores=workers)
  bad <- which(!vapply(result,is.list,TRUE))
  if (length(bad)) stop(stage," comparison ",bad[1L]," ",result[[bad[1L]]])
  effects <- rbindlist(lapply(result,"[[","effects"))
  print(effects[mode=="map30" & summary=="ratio" & comparison=="absolute",
          .(region,adjust,early,adult,interaction,low,high)])
  write_precise(effects,paste0(prefix,"estimates.tsv"))
  write_precise(rbindlist(lapply(result,"[[","libraries")),paste0(prefix,"samples.tsv.gz"))
  cat("Saved",nrow(effects),"conditional comparisons at",prefix,"\n")
}
