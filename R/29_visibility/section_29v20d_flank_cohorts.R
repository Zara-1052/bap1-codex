# 29_visibility/section_29v20d_flank_cohorts.R
# What does equalizing depth do to the difference between rank and ordinary flank assignments?
# Unit    one equal-depth response per library and trial, then one mean per library
# Inputs  29v20c counts and cohort, 29v17 flank weights and 29ps16 original paired counts
# Outputs cohort comparison, library scores and age estimates in 29_visibility/historical/flank_depth
# From research/R in mariner_env run
# Rscript 29_visibility/section_29v20d_flank_cohorts.R

library(data.table)
setDTthreads(1L)
source("29_visibility/depth_age.R")
dest <- "29_visibility/historical/flank_depth"
roster <- fread(file.path(dest, "roster.tsv"))
windows <- fread(file.path(dest, "flanks.tsv.gz"))
thin <- readRDS(file.path(dest, "flank_trials.rds"))
prior <- fread("29_position/tables/reference/blocks_and_sides.tsv.gz")
weights <- fread(file.path(out, "k36_metrics_flanks_weights.tsv.gz"))
sites <- fread("29_sides/tables/side_measures.tsv.gz", select = c("landmark", "chrom"))
weights <- weights[population == "all" & driver == baseline & driver %in% c("usual", "rank")]

# 1. An early version required exactly 16 columns and used the first
# eight and last eight positions as the age groups. It cannot run on
# the 12 balanced profiles. Test the condition before applying any model.
meta <- roster[role == "balanced"][order(analysis_position)]
age_split <- function(x) {
  if (nrow(x) != 16L) return(rep(NA_character_, nrow(x)))
  rep(c("P12", "adult"), each = 8L)
}
cohorts <- rbindlist(lapply(c("planned", "mapped", "balanced"), function(label) {
  d <- switch(label, planned = roster, mapped = roster[mapped == TRUE], balanced = meta)
  counts <- table(d$stage, d$condition)
  data.table(panel = label, run = d$run, measured = d$mapped, stage = d$stage,
             condition = d$condition, original_age = age_split(d),
             fixed_shape = nrow(d) == 16L, can_fit = all(d$mapped) &&
               all(counts["adult",] == 4L) && length(unique(counts["P12",])) == 1L &&
               all(counts["P12",] %in% c(2L, 4L)))
}))
print(cohorts[, .(rows = .N, missing = sum(!measured), fixed_shape = unique(fixed_shape),
                  can_fit = unique(can_fit)), by = panel])
write_precise(cohorts, file.path(dest, "cohorts.tsv"))
stopifnot(all(cohorts[panel == "planned", original_age == stage]),
          all(cohorts[panel == "balanced", can_fit]), identical(meta$key, meta$run))
if (nrow(meta) < 16L) cat("Available-cohort demonstration only. No sixteen-library estimate.\n")

# 2. Start with one band. The weight on a left flank denotes its mass
# in the higher H3K36me2 arm. Count the *same* loci again with the left
# and right masses reversed to form the comparison arm.
flank_response <- function(band) {
  rows <- lapply(c("left", "right"), function(side) {
    i <- which(windows$panel == side & windows$region == band)
    i[match(sites$landmark, windows$key[i])]
  })
  names(rows) <- c("left", "right")
  for (i in rows)
    stopifnot(length(i) == 4437L, identical(windows$chrom[i], sites$chrom),
              identical(windows$key[i], sites$landmark))
  direct <- thinned <- list()
  boot <- chromosome_draws(sites$chrom)
  for (ref in mask_labels) {
    columns <- paste0(meta$run, "_", ref)
    whole <- lapply(rows, function(i) {
      k <- prior[windows[i], on = c("panel", "region", "key"), which = TRUE]
      as.matrix(prior[k, ..columns])
    })
    repeated <- lapply(rows, function(i) thin[[ref]][i, meta$run, , drop = FALSE])
    for (method in c("usual", "rank")) {
      arm <- weights[region == band & driver == method]
      arm <- arm[match(sites$landmark, landmark)]
      stopifnot(identical(arm$landmark, sites$landmark))
      w <- as.matrix(arm[, .(left, right)])
      raw <- measured_response(whole, w, sites$chrom, boot)
      # The standalone proposal applied the trial equation even to
      # observed samples. Keep their chromosome resamples separately.
      one <- trial_response(lapply(whole, function(m) array(m, c(dim(m), 1L))), w)
      for (metric in names(one)) {
        stopifnot(max(abs(raw[[metric]]$value - one[[metric]]$value[,1])) < 1e-9)
        raw[[metric]]$value <- one[[metric]]$value[,1]
      }
      direct[[ref]][[method]] <- raw
      thinned[[ref]][[method]] <- trial_response(repeated, w)
    }
  }
  list(observed = direct, thinned = thinned)
}
inner <- flank_response("inner")
print(data.table(run = meta$run, observed = inner$observed$hard$rank$share$value,
                 equal_depth = rowMeans(inner$thinned$hard$rank$share$value)))

# 3. The proposed standalone table also included a thinning-by-rank
# difference. Subtract usual from rank within a library at each depth,
# then subtract the observed difference from each trial difference.
# A trial changes technical depth only. It never adds a new animal.
summarize_band <- function(band, response) {
  rows <- list()
  for (metric in c("ratio", "share", "ordering")) {
    panels <- depth_changes(response$observed, response$thinned, metric)
    for (ref in mask_labels) {
      panels$thin_minus_recorded[[ref]]$rank_minus_usual <- profile_difference(
        panels$equal_depth[[ref]]$rank_minus_usual, panels$recorded[[ref]]$rank_minus_usual)
    }
    for (level in names(panels)) for (ref in names(panels[[level]])) {
      profiles <- panels[[level]][[ref]]
      depth <- switch(level, recorded = "observed", thin_minus_recorded = "thin_minus_observed",
                      equal_depth = "equal_depth")
      for (driver in names(profiles)) {
        key <- data.table(region = band, method = ref, driver, metric, depth)
        rows[[length(rows) + 1L]] <- depth_summary(profiles[[driver]], meta, key)
      }
    }
  }
  list(effects = rbindlist(lapply(rows, "[[", "effects"), fill = TRUE),
       samples = rbindlist(lapply(rows, "[[", "samples")))
}
bands <- list(inner = summarize_band("inner", inner))
for (band in c("near", "outer")) bands[[band]] <- summarize_band(band, flank_response(band))
effects <- rbindlist(lapply(bands, "[[", "effects"))
samples <- rbindlist(lapply(bands, "[[", "samples"))
extra <- effects[driver == "rank_minus_usual" & depth == "thin_minus_observed"]
print(extra[age == "adult_minus_early", .(region, method, metric, estimate, low, high)])
write_precise(effects, file.path(dest, "cohort_effects.tsv"))
write_precise(samples, file.path(dest, "cohort_samples.tsv.gz"))
write_precise(extra, file.path(dest, "thinning_by_rank.tsv"))
cat("Saved", nrow(effects), "contrasts and", nrow(samples), "scores in", dest, "\n")
