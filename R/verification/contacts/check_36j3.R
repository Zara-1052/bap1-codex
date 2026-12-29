source("verification/contacts/architecture.R")
files <- c("boundary_effects.tsv","boundary_projections.tsv","recovered_effects.tsv",
           "boundary_local.tsv","boundary_local_reassigned.tsv")
write_comparisons(lapply(files, verify_architecture), "36j3.tsv")
