# Helpers for verification only. Inputs are two independently generated tables.
# Check row order when no keys are provided. Otherwise require one-to-one keys
# before ordering both copies. Never silently discard a row or missing value.
suppressPackageStartupMessages(library(data.table))
source("shared/precision.R")
setDTthreads(1L)
check_columns <- function(actual, reference, stage, keys = NULL, fields = NULL,
                          tolerance = 0, relative = 0, exact = character()) {
    a <- as.data.table(actual)
    b <- as.data.table(reference)
    # A matrix keeps column labels in dimnames, not names. Resolve the
    # default only after conversion and never accept an empty comparison.
    if (is.null(fields)) fields <- names(b)
    if (!length(fields)) stop(stage, " has no measurement fields")
    if (nrow(a) != nrow(b)) stop(stage, ": ", nrow(a), " rows vs ", nrow(b))
    if (length(setdiff(c(keys, fields), intersect(names(a), names(b))))) {
        stop(stage, " missing ", paste(setdiff(c(keys, fields), intersect(names(a), names(b))), collapse = ", "))
    }
    if (length(keys)) {
        for (z in list(a, b)) if (anyDuplicated(z, by = keys)) {
            print(z[duplicated(z, by = keys)][1]); stop(stage, " repeated key")
        }
        a <- a[do.call(base::order, unname(as.list(a[, ..keys])))]
        b <- b[do.call(base::order, unname(as.list(b[, ..keys])))]
    }
    rbindlist(lapply(unique(c(keys, fields)), function(field) {
        x <- a[[field]]
        y <- b[[field]]
        strict <- field %in% c(keys, exact) || !is.numeric(x) || !is.numeric(y)
        ok <- is.na(x) == is.na(y)
        usable <- !is.na(x) & !is.na(y)
        difference <- rep(0, nrow(a))
        if (strict) {
            ok[usable] <- if (is.numeric(x) && is.numeric(y)) {
                x[usable] == y[usable]
            } else {
                as.character(x[usable]) == as.character(y[usable])
            }
            difference[!ok] <- Inf
        } else {
            finite <- usable & is.finite(x) & is.finite(y)
            ok[usable & !finite] <- x[usable & !finite] == y[usable & !finite]
            difference[finite] <- abs(as.numeric(x[finite]) - as.numeric(y[finite]))
            ok[finite] <- difference[finite] <= tolerance + relative * abs(y[finite])
        }
        failures <- sum(!ok)
        worst <- if (failures) which(!ok)[1] else if (any(difference > 0)) which.max(difference) else NA_integer_
        if (failures) {
            print(a[worst, unique(c(keys, field)), with = FALSE])
            print(b[worst, unique(c(keys, field)), with = FALSE])
        }
        data.table(stage, field, n = nrow(a), missing = sum(is.na(x)),
                   abs_tol = if (strict) 0 else tolerance, rel_tol = if (strict) 0 else relative,
                   max_abs = max(c(difference, 0)), different = sum(difference > 0),
                   failures, row = worst,
                   record = if (is.na(worst) || !length(keys)) "" else paste(unlist(a[worst, ..keys]), collapse = "|"))
    }))
}
write_comparisons <- function(checks, file) {
    if (!length(checks) || any(!vapply(checks,function(x) is.data.frame(x) && nrow(x) > 0L,TRUE))) {
        stop("Empty comparison in ",file)
    }
    results <- rbindlist(checks, use.names = TRUE)
    write_precise(results, file.path("verification/contacts", file))
    print(results[, .(fields = .N, largest = max(max_abs), failures = sum(failures)), by = stage])
    if (any(results$failures)) {
        print(results[failures > 0])
        stop("Unresolved comparison in ", file)
    }
    cat("All checked fields met the specified criteria. See verification/contacts/", file, "\n", sep = "")
}
