# Rscript verification/contacts/check_32q_33k2.R
# Exact counts, including usable resamples. Ten-digit printed precision
# plus 1e-12 absolute allowance for rank moments and interpolation.
source("verification/contacts/compare.R")
orig <- "../investigations/contacts/results"
orientation <- "32_promoters/tables"
switches <- "33_compartments/tables"
a <- readRDS(file.path(orientation, "orientation_resampling.rds"))
b <- readRDS(file.path(switches, "switch_resampling.rds"))
stopifnot(identical(a$draws, b$draws), nrow(a$draws) == 5001L, all(rowSums(a$draws) == 19L))
checks <- list()
for (file in c("orientation_intervals.tsv","switch_atlas_intervals.tsv")) {
    first <- startsWith(file, "orientation")
    keys <- if (first) c("subset","measure") else c("comparison","outcome")
    x <- fread(file.path(if (first) orientation else switches, file))
    y <- fread(file.path(orig, file))
    checks[[file]] <- check_columns(x, y, file, keys = keys, tolerance = 1e-12,
                      relative = 5e-10, exact = names(y)[vapply(y, is.integer, TRUE)])
}
write_comparisons(checks, "32q_33k2.tsv")
