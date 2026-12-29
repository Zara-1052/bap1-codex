source("verification/contacts/architecture.R")
files <- c("separation_values.tsv.gz","separation_effects.tsv","reference_models.tsv","reference_predictions.tsv.gz")
write_comparisons(lapply(files, verify_architecture), "36l45.tsv")
