# shared/precision.R
# For numerical tables preserve 17 significant decimal digits, including
# positive probabilities smaller than the smallest *normal* double.
# Base sprintf avoids the subnormal-number conversion of data.table 1.17.8
# seen for two adult hmc_p values in the first historical export.
write_precise <- function(x, file, digits = 17L) {
  x <- as.data.frame(x, check.names = FALSE)
  fields <- names(x)[vapply(x, is.double, TRUE)]
  for (field in fields) {
    value <- x[[field]]
    if (inherits(value, c("Date","POSIXct"))) next
    text <- sprintf(paste0("%.", digits, "g"), value)
    text[is.na(value)] <- NA_character_
    x[[field]] <- text
  }
  data.table::fwrite(x, file, sep = "\t", na = "NA", quote = "auto")
}
