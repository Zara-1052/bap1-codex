# verification/chromatin/compare_tables.R
# Explicit keys, fields and numerical bounds are supplied by the study check.
# Retain the largest discrepancy per field even when within tolerance.
library(data.table)
setDTthreads(1L)
compare_tables <- function(label, fresh, archived, key, continuous = character(),
                           atol = 0, rtol = 0, thresholds = list(), unique_key = TRUE,
                           directory = "verification/chromatin/fields") {
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  read_input <- function(x) {
    if (is.character(x) && length(x) == 1L)
      return(fread(x, na.strings = c("NA", ""), check.names = FALSE, integer64 = "double"))
    as.data.table(copy(x))
  }
  x <- read_input(fresh)
  y <- read_input(archived)
  stopifnot(setequal(names(x), names(y)), all(key %in% names(x)), all(continuous %in% names(x)))
  setcolorder(y, names(x))
  if (unique_key) {
    for (d in list(x, y)) if (anyDuplicated(d, by = key)) {
      print(head(d[duplicated(d, by = key), ..key]))
      stop(label, " duplicated key")
    }
  }
  if (nrow(x) != nrow(y) || (unique_key && (nrow(x[!y, on = key]) || nrow(y[!x, on = key])))) {
    print(head(x[!y, on = key, ..key]))
    print(head(y[!x, on = key, ..key]))
    stop(label, " unmatched keys or unequal row counts ", nrow(x), " vs ", nrow(y))
  }
  setorderv(x, key)
  setorderv(y, key)
  key_at <- function(i) if (is.na(i)) "" else paste(as.character(x[i, ..key]), collapse = "|")
  comparison <- rbindlist(lapply(names(x), function(name) {
    a <- x[[name]]
    b <- y[[name]]
    numeric_method <- name %in% continuous
    different <- xor(is.na(a), is.na(b))
    both <- !is.na(a) & !is.na(b)
    crossed <- rep(FALSE, length(a))
    max_error <- 0
    i <- NA_integer_
    if (numeric_method) {
      stopifnot(is.numeric(a) || all(is.na(a)), is.numeric(b) || all(is.na(b)))
      finite <- both & is.finite(a) & is.finite(b)
      different[both & !finite] <- a[both & !finite] != b[both & !finite]
      errors <- rep(0, length(a))
      errors[finite] <- abs(a[finite] - b[finite])
      different[finite] <- errors[finite] > atol + rtol * abs(b[finite])
      if (length(errors)) {
        i <- which.max(errors)
        max_error <- errors[i]
        if (max_error == 0) i <- NA_integer_
      }
      for (threshold in thresholds[[name]]) {
        crossed[both] <- crossed[both] | ((a[both] < threshold) != (b[both] < threshold)) |
          ((a[both] > threshold) != (b[both] > threshold))
      }
    } else {
      if (is.factor(a) || is.factor(b) || !identical(class(a), class(b)) &&
          !(is.numeric(a) && is.numeric(b))) {
        a <- as.character(a)
        b <- as.character(b)
      }
      different[both] <- a[both] != b[both]
    }
    if (any(different | crossed)) {
      i <- which(different | crossed)[1L]
      cat(label, name, "first disagreement", key_at(i), "computed", as.character(a[i]),
          "archived", as.character(b[i]), "\n")
    }
    data.table(field = name, n = length(a), missing = sum(is.na(a)),
               missing_changed = sum(xor(is.na(a), is.na(b))),
               atol = if (numeric_method) atol else 0, rtol = if (numeric_method) rtol else 0,
               max_abs_error = max_error, beyond = sum(different), crossings = sum(crossed),
               example = key_at(i), computed = as.character(a[i]), archived = as.character(b[i]))
  }))
  fwrite(comparison, file.path(directory, paste0(label, ".tsv")), sep = "\t", na = "NA")
  cat(label, nrow(x), "rows,", ncol(x), "fields, maximum error", max(comparison$max_abs_error),
      "beyond", sum(comparison$beyond), "threshold changes", sum(comparison$crossings), "\n")
  if (any(comparison$beyond > 0 | comparison$crossings > 0)) stop("Inspect ", label)
  invisible(comparison)
}
