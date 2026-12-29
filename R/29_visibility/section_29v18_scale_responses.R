# 29_visibility/section_29v18_scale_responses.R
# Does the age difference in H3K27me3 survive changes in H3K36me2 scale?
# Unit    a high-versus-low score per H3K27me3 library and a difference of genotype effects across ages
# Inputs  29v16–17 split-averaged weights, 29l0 and 29s05 H3K27me3 measurements
# Outputs 29_visibility/tables/ k36_metrics_center and k36_metrics_flanks effects and sample scores
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v18_scale_responses.R

library(data.table)
setDTthreads(1L)
source("29_visibility/scale_responses.R")
sites <- readRDS("29_polycomb/tables/connected/four_input.rds")
flanks <- readRDS("29_sides/tables/map30.rds")
side_key <- fread("29_sides/tables/side_measures.tsv.gz",select=c("landmark","chrom"))
meta <- as.data.table(sites$samples)[assay %in% c("early","adult")]
stopifnot(identical(meta$assay,rep(c("early","adult"),each=8L)),identical(meta$key,flanks$ids),
          identical(flanks$landmark,side_key$landmark))

# 29v18.1  Inspect the two distinct center scores ----
# The pooled ratio divides weighted mean fragment CPM. The
# average-log comparison adds 0.25 CPM at each site and then
# averages the logarithms. The first is more influenced by
# sites with many fragments.
cpm <- function(x)cbind(x[,1L,],x[,2L,])
center <- cbind(cpm(sites$signals$early_cpm),cpm(sites$signals$adult_cpm))
measurements <- c(list(center=list(signal=center)),flanks$values)
primary <- fread(file.path(out,"k36_metrics_center_weights.tsv.gz"))[driver=="usual"]
stopifnot(identical(primary$landmark,sites$signals$landmark))
ratio <- log2(colSums(center*primary$upper)/colSums(center*primary$lower))
meanlog <- colSums(log2(center+.25)*(primary$upper-primary$lower))
print(data.table(library=meta$key,ratio,meanlog))

# 29v18.2  Preserve each weighting scheme on the complete population ----
# The positive-only flank subset removes sites before estimating
# weights. Their restored zero weights preserve comparability when
# subtracting the full-site effect on the same genomic draws.
for (group in c("center","flanks")) {
  roster <- if (group=="center") sites$sites else side_key
  rotations <- reference_weights(group)
  draws <- chromosome_draws(roster$chrom)
  lookup <- values <- list()
  for (id in names(rotations)) {
    x <- rotations[[id]]
    stamp <- x[1L,..scale_fields]
    band <- stamp$region
    stopifnot(identical(x$landmark,roster$landmark))
    w <- if (group=="center") as.matrix(x[,.(upper,lower)]) else as.matrix(x[,.(left,right)])
    response <- measured_response(measurements[[band]],w,roster$chrom,draws)
    if (group=="center" && stamp$driver=="usual")
       stopifnot(max(abs(response$ratio$value-ratio))<1e-12,max(abs(response$meanlog$value-meanlog))<1e-12)
    version <- paste(band,stamp$population,stamp$driver,stamp$baseline)
    lookup[[version]] <- stamp
    values[[version]] <- response
  }

  # 29v18.3  Difference the same observations before estimating age effects ----
  # Separate re-ranking from re-estimating the control constraint.
  # For pure logs also isolate the effect of removing zero values.
  rows <- list()
  for (id in names(values)) {
    tag <- lookup[[id]]
    region <- tag$region
    cohort <- tag$population
    driver <- tag$driver
    tests <- c(none="")
    if (driver!="usual") tests <- c(tests,usual=paste(region,cohort,"usual usual"))
    if (cohort!="all") tests <- c(tests,whole_usual=paste(region,"all usual usual"))
    if (driver!=tag$baseline) tests <- c(tests,own_baseline=paste(region,cohort,driver,driver))
    for (reference in names(tests)) {
      before <- tests[[reference]]
      if (nzchar(before) && !before %in% names(values)) stop("Missing comparison ",before)
      measured <- values[[id]]
      if (nzchar(before)) {
        same <- vapply(names(measured),function(k) all(measured[[k]]$value==values[[before]][[k]]$value),TRUE)
        if (all(same)) next
        measured <- Map(profile_difference,measured,values[[before]])
      }
      for (metric in names(measured)) {
        key <- cbind(tag,subtract=reference,measure=metric)
        rows[[length(rows)+1L]] <- score_ages(measured[[metric]],meta,key)
      }
    }
  }
  effects <- rbindlist(lapply(rows,"[[","effects"))
  individual <- rbindlist(lapply(rows,"[[","samples"))
  prefix <- file.path(out,paste0("k36_metrics_",group,"_"))
  write_precise(effects,paste0(prefix,"effects.tsv"))
  write_precise(individual,paste0(prefix,"samples.tsv.gz"))
  print(effects[subtract=="none" & driver==baseline & age=="adult_minus_early" & measure=="ratio",
                .(region,population,driver,estimate,low,high,chr_low,chr_high)])
  cat(group,nrow(effects),"effects and",nrow(individual),"library values in",out,"\n")
}
