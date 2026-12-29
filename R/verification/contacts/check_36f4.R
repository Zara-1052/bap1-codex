# Confirm the public extension, including each normalization and coverage.
source("verification/contacts/architecture.R")
checks <- lapply(c("range_values.tsv.gz","external_range_effects.tsv","external_range_scores.tsv"),
                 verify_architecture)
write_comparisons(checks, "36f4.tsv")
