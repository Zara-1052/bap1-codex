source("verification/contacts/architecture.R")
files <- c("reselected.tsv","reselected_pairs.tsv","sorted_granule_genes.tsv.gz",
           "sorted_granule_regions.tsv","sorted_granule_contrasts.tsv")
write_comparisons(lapply(files, verify_architecture), "36h56.tsv")
