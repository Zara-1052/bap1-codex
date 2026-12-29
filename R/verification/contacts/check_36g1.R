source("verification/contacts/architecture.R")
checks <- lapply(c("correlations.tsv","identity.tsv"), verify_architecture)
write_comparisons(checks, "36g1.tsv")
