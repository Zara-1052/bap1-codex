# Every lab metric is preserved as a column in the later wide file.
source("verification/contacts/architecture.R")
checks <- lapply(c("range_effects.tsv","range_scores.tsv"), verify_architecture)
lab <- fread(file.path(tables36, "range_lab_values.tsv.gz"))
ref <- fread(file.path(original36, "range_values.tsv.gz"), select = names(lab))
checks[["lab"]] <- check_columns(lab, ref, "all lab range measurements",
                                 tolerance = 1e-12, relative = 5.1e-11, exact = "idx")
# The raw grid used for the independent 100 kb recount was produced
# before the change to compensated sums of 25 kb PC1. Confirm identity
# for all four inputs to that check, regardless of the PC1 summaries.
current <- readRDS(file.path(tables36, "lab_profiles.rds"))
prior <- readRDS("verification/contacts/36c_initial/lab_profiles.rds")
fields <- grep("^idx$|^raw_(color|w_ultra|w_near)_", names(current), value = TRUE)
checks$recount <- check_columns(current, prior, "36f2 recount inputs", fields = fields)
write_comparisons(checks, "36f1.tsv")
