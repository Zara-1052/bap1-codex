# 29_polycomb/section_29e2_matched_differences.R
# Do the early response, K36 measurements and RING1B distinguish matched adult me3 responses?
# Unit    a weighted difference between extreme H3K27me3 groups, with chromosomes resampled
# Inputs  29e1 individual weights, 29d1 observed outcomes and 29b5 antibody alternatives
# Outputs 29_polycomb/tables/matching/ branch effects, alternative control readouts and chromosome draws
# From research/R in mariner_env run
# Rscript 29_polycomb/section_29e2_matched_differences.R

library(data.table)
setDTthreads(1L)
source("29_polycomb/matched_signals.R")
out <- match_root
calibration <- alternate_controls()
versions <- c("exchange_rescaled","exclude_rescaled")

# 29e2.1  Trace the weighted location-adjusted RING1B difference ----
# The original weights match measured covariates. They do not force
# balanced outcomes. Read the fitted denominator for each feature.
w <- readRDS(file.path(out,"branch_training_weights.rds"))[["me3_d loc"]]
training <- matching_population("training")
selected <- training[match(w$landmark,landmark)]
stopifnot(identical(selected$landmark,w$landmark))
print(head(data.table(landmark=w$landmark,high=w$is_high,w_upper=w$w_high,w_lower=w$w_low,ring=selected$ring_d)))
cat("Upper minus lower RING1B change",sum((w$w_high-w$w_low)*selected$ring_d),"\n")

# 29e2.2  Resample genomic units with these fitted weights held fixed ----
# Missing supplementary readouts have separate denominators. A chromosome
# carrying no observed weight for a feature contributes zero to both
# numerator and denominator, and an empty draw is omitted for that feature.
draws <- list()
for (scope in c("training","holdout","all")) {
  d <- with_alternative_controls(matching_population(scope),calibration)
  prefix <- file.path(out,paste0("branch_",scope,"_"))
  weights <- readRDS(paste0(prefix,"weights.rds"))
  values <- list()
  for (key in names(weights)) {
    w <- weights[[key]]
    x <- d[match(w$landmark,landmark)]
    stopifnot(identical(x$landmark,w$landmark))
    effects <- weighted_site_effects(x,w$w_high,w$w_low,fields=c(outcome_fields,versions))
    effects[,c("grouping","mode"):=list(w$grouping[1],w$mode[1])]
    values[[key]] <- effects
    use <- paste(sort(unique(x$chrom),method="radix"),collapse=",")
    if (is.null(draws[[use]])) draws[[use]] <- location_draws(x$chrom)
  }
  all <- rbindlist(values)
  print(all[grouping=="me3_d" & mode=="loc" &
      feature %in% c("ring_d","e_me3_d","k36me2_d","k36me3_d","e_zac_c",versions)])
  write_precise(all[feature %in% outcome_fields],paste0(prefix,"effects.tsv"))
  write_precise(all[feature %in% versions],paste0(prefix,"recalibrated.tsv"))
}
saveRDS(draws,file.path(out,"branch_chromosome_draws.rds"))
cat("Saved fixed-weight chromosome comparisons under",out,"\n")
