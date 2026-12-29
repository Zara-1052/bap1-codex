# Compare rows in specified order, or align by a complete unique key.
# Store one result per column including the worst row and any discrete changes.
# See PRECISION.md. Reports are tabular and retain failures.
read_check <- function(path, na.strings = c("NA", "")) {
  if (!file.exists(path)) stop("No file ", path)
  stream <- if (grepl("[.]gz$", path)) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(stream))
  read.delim(stream, check.names = FALSE, quote = "", comment.char = "",
             colClasses = "character", na.strings = na.strings)
}
compare_sheet <- function(observed, expected, label, key = NULL, exact = character(),
                          atol = 1e-12, rtol = 1e-12, hits = c("padj", "q"),
                          signed = c("log2FoldChange", "bap1")) {
  if (is.character(observed)) observed <- read_check(observed)
  if (is.character(expected)) expected <- read_check(expected)
  if (nrow(observed) != nrow(expected)) stop(label, " rows ", nrow(observed), " vs ", nrow(expected))
  if (!setequal(names(observed), names(expected))) {
    print(list(missing = setdiff(names(expected), names(observed)),
               extra = setdiff(names(observed), names(expected))))
    stop(label, " columns differ")
  }
  if (length(key)) {
    id <- function(frame) do.call(paste, c(frame[key], sep = "|"))
    i <- id(observed)
    j <- id(expected)
    if (anyDuplicated(i) || anyDuplicated(j)) stop("Repeated key ", label)
    if (!setequal(i, j)) {
      print(head(setdiff(i, j))); print(head(setdiff(j, i)))
      stop("Key mismatch ", label)
    }
    observed <- observed[match(j, i), , drop = FALSE]
  } else j <- as.character(seq_len(nrow(expected)))
  exact <- unique(c(exact, key))
  checks <- lapply(names(expected), function(column) {
    x <- observed[[column]]
    y <- expected[[column]]
    missing <- is.na(x) != is.na(y)
    use <- !is.na(x) & !is.na(y)
    a <- suppressWarnings(as.numeric(x))
    b <- suppressWarnings(as.numeric(y))
    numbers <- !any(is.na(a[use]) | is.na(b[use])) && any(use)
    integers <- numbers && all(a[use] == round(a[use]) & b[use] == round(b[use]))
    d <- numeric(length(y))
    diffs <- changes <- rep(FALSE, length(y))
    if (numbers) {
      d[use] <- abs(a[use] - b[use])
      d[is.nan(d)] <- 0
      finite <- use & is.finite(a) & is.finite(b)
      diffs[finite] <- d[finite] > (if (integers || column %in% exact) 0 else atol + rtol * abs(b[finite]))
      # Infinite limits denote a failed finite search. A finite estimate
      # or the opposite infinite endpoint is always a discrepancy.
      boundary <- use & !finite
      diffs[boundary] <- a[boundary] != b[boundary]
      if (column %in% hits) changes[use] <- (a[use] < .05) != (b[use] < .05)
      if (column %in% signed) changes[use] <- sign(a[use]) != sign(b[use])
    } else {
      if (all(toupper(c(x[use], y[use])) %in% c("TRUE", "FALSE"))) {
        x <- toupper(x)
        y <- toupper(y)
      }
      diffs[use] <- x[use] != y[use]
    }
    bad <- missing | diffs | changes
    k <- if (any(bad)) which(bad)[1] else if (any(d > 0)) which.max(d) else NA_integer_
    data.frame(table = label, field = column, rows = length(y), checked = sum(use),
               missing_disagreement = sum(missing), outside = sum(diffs), decision = sum(changes),
               max_abs = if (numbers) max(d) else NA_real_,
               largest_key = if (any(d > 0)) j[which.max(d)] else NA_character_,
               example_key = j[k], current = x[k], reference = y[k], pass = !any(bad))
  })
  do.call(rbind, checks)
}
write_checks <- function(checks, file) {
  write.table(checks, file, sep = "\t", quote = FALSE, row.names = FALSE)
  print(table(checks$pass))
  if (any(!checks$pass)) {
    print(head(checks[!checks$pass, ], 12))
    stop("Inspect differences in ", file)
  }
  cat(nrow(checks), "field comparisons in", length(unique(checks$table)), "tables\n")
}
