# Compare the full decomposition and all wider-mask projections, all locus
# assignments and all wide measurements, retaining missing values.
source("verification/contacts/architecture.R")
files <- c("decomposition.tsv","masks.tsv","wide_profiles.tsv.gz","wide_examples.tsv")
write_comparisons(lapply(files, verify_architecture), "36d23.tsv")
