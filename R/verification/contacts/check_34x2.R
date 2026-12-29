# Rscript verification/contacts/check_34x2.R
# Retain the original support decisions and compare every weighted
# outcome and interval direction, allowing 1e-8 for propagation of
# the constrained solution in addition to the 10-digit rounding term.
source("verification/contacts/axis_comparison.R")
keys <- c("n_quantiles","mark","balance","outcome")
checks <- list(effects = check_axis_table("k36_balance_effects.tsv",keys,tolerance = 1e-8,
                                           signs = c("interaction","chrom_low","chrom_high")))
write_comparisons(checks,"34x2.tsv")
