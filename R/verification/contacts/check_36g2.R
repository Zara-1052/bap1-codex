source("verification/contacts/architecture.R")
checks <- lapply(c("predict.tsv","predictions.tsv.gz"), verify_architecture)
write_comparisons(checks, "36g2.tsv")
