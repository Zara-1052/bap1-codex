source("verification/contacts/architecture.R")
files <- c("edge_effects.tsv","edge_projections.tsv","edge_correlations.tsv",
           "hub_values.tsv","hub_summary.tsv","hub_effects.tsv")
write_comparisons(lapply(files,verify_architecture), "36m34.tsv")
