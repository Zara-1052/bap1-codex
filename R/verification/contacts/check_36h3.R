source("verification/contacts/architecture.R")
files <- c("development_ratios.tsv","development_gaps.tsv","arms.tsv","label_permutations.tsv")
checks <- lapply(files, verify_architecture, exact = c("absolute_ge","assignments","sign_change"))
write_comparisons(checks, "36h3.tsv")
