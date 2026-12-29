# 33_compartments/trajectory_measures.R
# Keep age, genotype and library identities in a fixed biological order.
# This ordering is used by the age contrast and the hold-out calculations.
pc_samples <- c(paste0("ctrl_M", 1:3), paste0("mut_M", 1:3))
pc_fields <- c(paste0("P13_", pc_samples), paste0("adult_", pc_samples))
pc_cells <- c("young_ctrl", "young_mut", "adult_ctrl", "adult_mut")
pc_interaction <- function(values) {
    # Twelve measurements, three per cell. Welch-Satterthwaite degrees
    # of freedom account for the uncertainty in all four sample means.
    stopifnot(length(values) == 12L, all(is.finite(values)))
    cells <- matrix(values, nrow = 3L, dimnames = list(NULL, pc_cells))
    means <- colMeans(cells)
    variances <- apply(cells, 2, var) / 3
    early <- means[2] - means[1]
    adult <- means[4] - means[3]
    se <- sqrt(sum(variances))
    df <- sum(variances)^2 / sum(variances^2 / 2)
    delta <- adult - early
    half <- qt(.975, df) * se
    data.table(early_shift = early, adult_shift = adult, interaction = delta, se = se,
               t = delta / se, welch_df = df, p = 2 * pt(-abs(delta / se), df),
               ci_low = delta - half, ci_high = delta + half)
}

# The original 25 kb selection used all four combinations of positive and
# negative signs. Exactly zero satisfies neither condition.
control_crossings <- function(early, adult) {
    list(AB = early > 0 & adult < 0, BA = early < 0 & adult > 0,
         AA = early > 0 & adult > 0, BB = early < 0 & adult < 0)
}
