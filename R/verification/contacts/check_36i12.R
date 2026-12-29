source("verification/contacts/architecture.R")
checks <- lapply(c("epochs.tsv","epoch_samples.tsv","epoch_difference.tsv"), verify_architecture)
write_comparisons(checks, "36i12.tsv")
