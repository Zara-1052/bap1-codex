# 36_architecture/measurement_tables.R
# Carry measurements at full precision. Where the historical pipeline
# reopened its own TSV, reproduce that explicit 11-significant-digit
# boundary in memory. Callers keep the full measurements separately so
# the effect of export precision can be inspected by changing one line.
source("shared/decimal_input.R")
source("shared/precision.R")
after_export <- function(table, digits = 11L) {
    if (is.null(digits)) return(copy(table))
    fields <- names(table)[vapply(table, is.double, TRUE)]
    if (!length(fields)) return(copy(table))
    values <- as.data.frame(lapply(as.data.frame(table)[fields], function(x) {
        result <- sprintf(paste0("%.", digits, "g"), x)
        result[is.na(x)] <- "NA"
        result
    }), check.names = FALSE)
    rounded <- reparse_decimal(values)
    answer <- copy(as.data.table(table))
    for (field in fields) set(answer, j = field, value = as.numeric(rounded[[field]]))
    answer
}

# Standardize within each input column using the population SD. Drop
# missing values only in the single-cell profiles, where an unobserved
# contact cannot be interpreted as a zero sequence composition.
standardize_mb <- function(x, na.rm = FALSE) {
    if (is.null(dim(x))) {
        centered <- x - mean(x, na.rm = na.rm)
        return(centered / sqrt(mean(centered^2, na.rm = na.rm)))
    }
    centered <- sweep(as.matrix(x), 2, colMeans(x, na.rm = na.rm), "-")
    sweep(centered, 2, sqrt(colMeans(centered^2, na.rm = na.rm)), "/")
}
