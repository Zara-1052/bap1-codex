source("verification/contacts/architecture.R")
files <- c("chd4_depth.tsv","chd4_samples.tsv","chd4_summary.tsv","cross_perturbation.tsv")
write_comparisons(lapply(files, verify_architecture), "36k23.tsv")
