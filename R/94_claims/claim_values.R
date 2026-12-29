# 94_claims/claim_values.R
# One row per component of a reported value or range. "stated" is the
# number as printed in the original report. "then" applies the review's
# specification, including any earlier publication precision. "updated"
# retains full precision under the named change in the calling section.
# The separate verification files compare these values with the review.
source("shared/precision.R")
claim_values <- function(id, label, stated, then, updated = then, digits = 2,
                         unit = "log2", change = "same", wording = NA_character_) {
  stopifnot(length(label) == length(then), length(updated) == length(then),
            length(stated) == length(then), all(is.finite(then)), all(is.finite(updated)))
  data.frame(id, component = seq_along(then), label, unit, digits,
             stated = as.numeric(stated), then = as.numeric(then), updated = as.numeric(updated),
             change, wording, stringsAsFactors = FALSE)
}
# An upstream TSV can round significant digits, independently of the
# number of decimal places chosen later when quoting its results.
published_digits <- function(value, digits) as.numeric(sprintf(paste0("%.", digits, "g"), value))
