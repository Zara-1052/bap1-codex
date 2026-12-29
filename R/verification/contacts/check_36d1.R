# The empirical assignment multiples are exact. The independent linear
# solves are checked against the original 11-digit exports.
source("verification/contacts/architecture.R")
names <- c("projections.tsv","library_projections.tsv","axis_correlations.tsv",
           "measurement_agreement.tsv","depth_effects.tsv")
checks <- lapply(names, verify_architecture)
write_comparisons(checks, "36d1.tsv")
