# Rscript verification/contacts/check_39c2.R
# Retain the four archived 1.5-fold counts and the original normalized
# estimates. Use the same numerical tolerance as the direct review.
source("verification/contacts/compare.R")
out <- "39_contact_reviews/tables"
ref <- "../investigations/gene_contacts/results"
d <- fread(file.path(out, "strict_ratio.tsv"))
thresholds <- fread(file.path(ref, "thresholds.tsv"))[variant == "raw_one"]
normal <- fread(file.path(ref, "tie_sensitivity.tsv"))[threshold == .2]
setnames(normal, c("group", "key", "estimate", "lo", "hi"), c("side", "mark", "original_gap", "original_lower", "original_upper"))
keys <- c("age", "side", "mark")
checks <- list()
counts <- unique(d[cutoff == 1.5, .(age, side, primary = normalized, division = direct, disagree = changed)])
checks$counts <- check_columns(counts, thresholds, "raw-pixel support", c("age", "side"),
                                c("primary", "division", "disagree"))
checks$effects <- check_columns(d[cutoff == 1.5], normal, "raw-pixel normalized effects",
    keys, c("original_gap", "original_lower", "original_upper"), tolerance = 1e-10)
write_comparisons(checks, "39c2_tie_effects.tsv")
