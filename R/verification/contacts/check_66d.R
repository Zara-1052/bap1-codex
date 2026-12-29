# Rscript verification/contacts/check_66d.R
# Site values are checked bit-for-bit by check_66d2.R. Only the sums of
# native single-precision fractions may have a final double rounding error.
# Allow 1e-9 absolute, less than 1e-14 of a typical chromosome sum.
source("verification/contacts/compare.R")
source("66_noncg/pilot_sites.R")
out <- "66_noncg/tables"
original <- "../investigations/noncg/results"
header <- function(path) fread(path, colClasses = c(mtime_ns = "character"))
counts <- function(path) fread(path, colClasses = c(source_mtime = "character"))
x <- counts(file.path(out,"pilot_extract_qc.tsv"))
y <- counts(file.path(original,"pilot_extract_qc.tsv"))
inputs <- header(file.path(out, "pilot_inputs.tsv"))
whole <- fread(file.path(out,"pilot_whole_counts.tsv"))
stopifnot(all(whole$combined == whole$header), all(whole$track == inputs$track))
checks <- list(
    check_columns(inputs, header(file.path(original,"pilot_inputs.tsv")), "whole-track metadata"),
    check_columns(x,y,"chromosome observations", keys = c("chr","track"),
               tolerance = 1e-9, exact = setdiff(names(y), "sum_fraction")))
print(x[, .(n_obs = sum(as.numeric(n_obs)), validated = sum(validated),
              invalid = sum(n_invalid), positive = sum(positive)), by = decoder])
write_comparisons(checks, "66d.tsv")
