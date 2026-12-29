# Library rotations for PC1 and the separate trans-contact checks.
source("33_compartments/trajectory_measures.R")
rotation_ids <- CJ(young_ctrl = 1:3, young_mut = 1:3, adult_ctrl = 1:3, adult_mut = 1:3)
# Select with two libraries per genotype and age. Evaluate with the third.
held_values <- function(pc, number) {
    stopifnot(identical(colnames(pc), pc_fields), all(number %in% 1:3), length(number) == 4L)
    first <- c(1L, 4L, 7L, 10L)
    all_three <- pc[, first] + pc[, first + 1L] + pc[, first + 2L]
    observed <- pc[, first - 1L + number]
    selecting <- (all_three - observed) / 2
    colnames(selecting) <- colnames(observed) <- pc_cells
    # PC1 was supplied in thousandths, so six decimals contain every
    # exact pair average. Use the same guard at the zero threshold.
    list(raw = selecting, fit = round(selecting, 6L), test = observed)
}

# Membership is determined entirely by selecting tracks. The 'higher'
# subset need not have a positive adult mutant PC1.
held_groups <- function(fit, shared_bp, threshold = .2) {
    early <- fit[, "young_ctrl"]
    adult <- fit[, "adult_ctrl"]
    mutant <- fit[, "adult_mut"]
    change <- round(mutant - adult, 6L)
    flip <- early > 0 & adult < 0
    strict <- early > threshold & adult < -threshold
    list(all = flip, higher = flip & change > threshold, rest = flip & change <= threshold,
         in_A = flip & mutant > 0, in_B = flip & mutant < 0, lower = flip & change < 0,
         in_A_and_higher = flip & mutant > 0 & change > threshold,
         high_confidence_flip = strict, high_confidence_higher = strict & change > threshold,
         high_confidence_in_A = strict & mutant > 0,
         higher_shared_bp = flip & change > threshold & shared_bp >= 500L)
}
