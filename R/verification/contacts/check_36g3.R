source("verification/contacts/architecture.R")
checks <- lapply(c("cross_time.tsv","timing.tsv","timing_predictions.tsv.gz"), verify_architecture)
write_comparisons(checks, "36g3.tsv")
