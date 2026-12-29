# Compare review releases by their full keys. These estimates are
# stored as unrounded doubles. Include a separate 1e-9 absolute term
# for FFT sums and t quantiles, 1e-9 relative for percent conversions.
source("verification/contacts/compare.R")
review <- "../reviews/synthesis_contacts"
output <- "39_contact_reviews/tables"
contact_review <- function(file, keys, exact = character(), original = "results", current = output,
                           tolerance = 1e-9, relative = 1e-9) {
    measured <- fread(file.path(current,file), na.strings = c("NA",""))
    reference <- fread(file.path(review,original,file), na.strings = c("NA",""))
    strict <- names(reference)[vapply(reference, is.integer, TRUE)]
    check_columns(measured, reference, file, keys, tolerance = tolerance, relative = relative,
                  exact = unique(c(strict, exact, "two_sided_fraction","n_pairs","all_bins","arms","chromosomes")))
}
