# shared/age_effects.R
# Estimate a mutant contrast in each cohort, then compare independent ages.
# Matrices have libraries in rows and one outcome per column. The row names
# are checked before grouping, even when the number of libraries agrees.
source("20_fragments/library_contrasts.R")
primary_tracks <- function() {
  tracks <- read.delim("02_chromatin_signals/tables/chromatin_tracks.tsv")
  subset(tracks, role == "primary")
}
dna_pools <- function() {
  samples <- read.delim("01_measurements/tables/evoc_samples.tsv")
  samples[c("sample_id","stage","condition","sex","batch")]
}
# For one mark, all differences use the same four sample groups. The two
# younger ages for GST each get a separate contrast against adult.
stage_effects <- function(values, stage, mutant, strata) {
  stopifnot(length(stage) == nrow(values), length(mutant) == length(stage),
            length(strata) == length(stage), !anyNA(stage))
  groups <- split(seq_along(stage), stage)
  estimates <- lapply(groups, function(rows) {
    contrast_libraries(values[rows, , drop = FALSE], mutant[rows], strata[rows])
  })
  if ("adult" %in% names(estimates)) {
    for (age in setdiff(names(estimates), "adult")) {
      estimates[[paste0("adult_minus_", age)]] <- compare_ages(estimates[[age]], estimates$adult)
    }
  }
  dplyr::bind_rows(estimates, .id = "age")
}
# Batch terms are assay specific. The test in chapter 20 includes
# permutation of genotype labels within each balanced batch.
track_effects <- function(values, tracks) {
  stopifnot(identical(rownames(values), tracks$track))
  sets <- split(seq_len(nrow(tracks)), tracks$mark)
  dplyr::bind_rows(lapply(sets, function(i) {
    stage_effects(values[i, , drop = FALSE], tracks$stage[i], tracks$condition[i] == "mut",
                  tracks$batch[i])
  }), .id = "mark")
}
pool_effects <- function(values, pools) {
  stopifnot(identical(rownames(values), pools$sample_id))
  strata <- paste(pools$sex, pools$batch, sep = "_")
  stage_effects(values, pools$stage, pools$condition == "mutant", strata)
}
# Assemble a region by sample matrix for each chemical species and total.
# Values are in percentage points. 'mc' and 'hmc' columns are fractions.
dna_percent <- function(measured, pools) {
  mc <- 100 * as.matrix(measured[paste0(pools$sample_id, "_mc")])
  hmc <- 100 * as.matrix(measured[paste0(pools$sample_id, "_hmc")])
  colnames(mc) <- colnames(hmc) <- pools$sample_id
  list(mc = mc, hmc = hmc, sum = mc + hmc)
}
