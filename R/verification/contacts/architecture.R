# verification/contacts/architecture.R
# The research TSV uses %.11g. Its maximum rounding error for finite
# numbers is 5e-11 relative. Keep a small absolute term for centering,
# linear solves and products. Explicit integer fields and discrete
# assignments are always compared without a tolerance.
source("verification/contacts/compare.R")
original36 <- "../investigations/architecture/results"
tables36 <- "36_architecture/tables"
verify_architecture <- function(name, absolute = 2e-9, relative = 5.1e-11, exact = character(),
                                keys = NULL, root = tables36, source = original36) {
    actual <- fread(file.path(root, name), na.strings = "NA")
    ref <- fread(file.path(source, name), na.strings = "NA")
    whole <- names(ref)[vapply(ref, function(x) is.integer(x) || is.logical(x), TRUE)]
    check_columns(actual, ref, name, keys = keys, tolerance = absolute, relative = relative,
       exact = unique(c(whole, exact, "n", "idx", "bins", "perm", "n25", "n100", "positive", "negative")))
}
