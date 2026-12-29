# 29_k36/section_29k14_independent_outcomes.R
# What follows a high H3K36 response in separate RNA and H3K27me3 libraries?
# Unit    an averaged site weight in each arm, then a paired difference for one library number
# Inputs  29k13 pooled weights, 29d1 sites and original measurement windows in 03b, 29b3 and 29l0
# Outputs 29_k36/tables/splits/ paired tests, library signals and chromosome-resampled intervals
# From research/R in mariner_env run
# Rscript 29_k36/section_29k14_independent_outcomes.R

library(data.table)
setDTthreads(1L)
source("29_k36/replicate_panels.R")
out <- split_root
scopes <- c("training","holdout","all")
signals <- me3_library_signals(matching_population("all"))

# 29k14.1  Separate a ratio of signals from a difference of logarithms ----
# The H3K27me3 contrast is log2(high / low) on weighted raw heights.
# The RNA values are already log2 CPM. Take high minus low in those
# units, then subtract control from mutant for each library pair.
library_contrasts <- function(d,w,rna) {
  stopifnot(identical(w$landmark,d$landmark))
  h <- w$w_high
  l <- w$w_low
  chromatin <- me3_readouts(signals,d$landmark,h,l)
  samples <- list(histone=chromatin$samples[,endpoint:="H3K27me3"])
  tests <- list(histone=chromatin$ratios[,.(metric=window,endpoint="H3K27me3",scale="log2_high_over_low",
              estimate=ratioD,lower=ratio_low,upper=ratio_high,pairs=4L,minimum,maximum)])
  subsets <- list(all=1:7,held=rna_held)
  for (label in names(subsets)) {
    i <- subsets[[label]]
    y <- rna[,c(i,7L+i)]
    high <- as.vector(crossprod(h,y))
    low <- as.vector(crossprod(l,y))
    value <- high-low
    n <- length(i)
    effects <- value[n+seq_len(n)]-value[seq_len(n)]
    tests[[label]] <- cbind(data.table(metric=label,endpoint="nuclear_RNA",scale="delta_log2_cpm"),
                            paired_interval(effects))
    samples[[label]] <- data.table(endpoint="nuclear_RNA",window=label,track=colnames(y),
                               upper=high,lower=low,log2contrast=value)
  }
  list(library=rbindlist(tests),readouts=rbindlist(samples,use.names=TRUE))
}

# 29k14.2  Measure the two kinds of uncertainty separately ----
# The paired test uses library numbers. A second interval samples
# chromosomes 2,000 times, keeping the 29k13 pooled weights fixed.
# Preserve the recalibrated controls as extra sensitivity readouts.
versions <- c("exchange_rescaled","exclude_rescaled")
calibration <- alternate_controls()
for (scope in scopes) {
  prefix <- file.path(out,paste0("k36_",scope,"_"))
  x <- readRDS(paste0(prefix,"weights.rds"))
  d <- with_alternative_controls(matching_population(scope),calibration)
  rna <- k36_panels(d)$rna
  draws <- location_draws(d$chrom)
  measured <- list()
  for (arm in split(x,by=c("mark","mode"),sorted=FALSE)) {
    a <- library_contrasts(d,arm,rna)
    a$chromosomes <- weighted_site_effects(d,arm$w_high,arm$w_low,fields=c(outcome_fields,versions),
                                          draws=draws,pooled=TRUE)
    measured[[length(measured)+1L]] <- lapply(a,function(t)
       t[,c("mark","mode"):=list(arm$mark[1L],arm$mode[1L])])
  }
  tests <- rbindlist(lapply(measured,"[[","library"))
  signals_by_sample <- rbindlist(lapply(measured,"[[","readouts"))
  resampled <- rbindlist(lapply(measured,"[[","chromosomes"))
  print(tests[metric %in% c("local","held"),.(mark,mode,metric,estimate,lower,upper,pairs)])
  write_precise(tests,paste0(prefix,"library.tsv"))
  write_precise(signals_by_sample,paste0(prefix,"readouts.tsv"))
  write_precise(resampled[feature %in% outcome_fields],paste0(prefix,"chromosomes.tsv"))
  write_precise(resampled[feature %in% versions],paste0(prefix,"recalibrated.tsv"))
}
cat("Saved library-level and chromosome-level estimates under",out,"\n")
