# For verification only. Compare a candidate and a reference table, with
# repeated keys retained. Without keys compare the rows in supplied order.
# Defaults require exact agreement for every field. Report the largest
# discrepancy even when it is inside the pre-specified tolerance.
read_tsv <- function(file) {
  data.table::fread(file, sep = "\t", na.strings = "NA", check.names = FALSE,
                    integer64 = "double", data.table = FALSE, showProgress = FALSE)
}

compare_tables <- function(candidate, reference, label, keys = NULL,
                           numeric_fields = character(), atol = 0, rtol = 0) {
  if (is.character(candidate)) candidate <- read_tsv(candidate)
  if (is.character(reference)) reference <- read_tsv(reference)
  if (nrow(candidate) != nrow(reference) || !setequal(names(candidate), names(reference))) {
    print(list(rows = c(nrow(candidate), nrow(reference)), extra = setdiff(names(candidate), names(reference)),
               absent = setdiff(names(reference), names(candidate))))
    stop(label, " table shape differs")
  }
  stopifnot(all(c(keys, numeric_fields) %in% names(reference)), !anyDuplicated(names(reference)))
  if (length(keys)) {
    align <- function(x) {
      if (anyNA(x[keys])) stop(label, " missing key")
      x[do.call(order, c(unname(lapply(x[keys], function(v) if (is.factor(v)) as.character(v) else v)),
                         list(method = "radix"))), , drop = FALSE]
    }
    candidate <- align(as.data.frame(candidate))
    reference <- align(as.data.frame(reference))
  }
  result <- lapply(names(reference), function(field) {
    a <- candidate[[field]]
    b <- reference[[field]]
    numeric <- is.numeric(a) && is.numeric(b)
    if (!numeric) {
      a <- as.character(a)
      b <- as.character(b)
    }
    known <- !is.na(a) & !is.na(b)
    different <- xor(is.na(a), is.na(b)) | (known & a != b)
    exact <- !field %in% numeric_fields
    error <- rep(0, length(a))
    if (numeric) error[different] <- abs(a[different] - b[different])
    error[different & (!known | !numeric)] <- Inf
    abs_limit <- if (exact) 0 else atol
    rel_limit <- if (exact) 0 else rtol
    bad <- different
    finite <- different & numeric & is.finite(error)
    if (numeric) bad[finite & known] <- error[finite & known] >
      abs_limit + rel_limit * abs(b[finite & known])
    at <- if (any(different)) which.max(error) else NA_integer_
    key <- if (is.na(at)) "" else if (!length(keys)) as.character(at) else
      paste(unlist(reference[at, keys, drop = FALSE], use.names = FALSE), collapse = "|")
    data.frame(table = label, field, rows = length(b), missing = sum(is.na(b)),
               changed = sum(different), failed = sum(bad), max_abs = max(c(0, error)),
               abs_limit, rel_limit, at = key, actual = as.character(a[at]),
               expected = as.character(b[at]), stringsAsFactors = FALSE)
  })
  do.call(rbind, result)
}
save_comparison <- function(result, path) {
  data.table::fwrite(result, path, sep = "\t", na = "")
  print(aggregate(cbind(changed, failed) ~ table, result, sum))
  if (any(result$failed)) {
    print(head(result[result$failed > 0, ], 20))
    stop("See ", path)
  }
  cat("Checked", nrow(result), "fields. Largest absolute difference", max(result$max_abs), "\n")
}
