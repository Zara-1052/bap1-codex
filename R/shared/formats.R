# shared/formats.R
# Readers for the original stored file formats. The R scripts calling these
# functions supply every coordinate, column selection and biological definition.
# The EC2 decoder environment can be replaced by setting RETICULATE_PYTHON
# before the first call. No installation or environment creation is required.
if (!nzchar(Sys.getenv("RETICULATE_PYTHON"))) {
  Sys.setenv(RETICULATE_PYTHON = "/data2/codex/work/environments/astra/bin/python")
}
Sys.setenv(PYTHONDONTWRITEBYTECODE = "1")

# Preserve original row order, column names, missing values and categories.
read_parquet <- function(path, columns = NULL, row_groups = NULL) {
  pq <- reticulate::import("pyarrow.parquet", convert = FALSE)
  if (!is.null(columns)) columns <- as.list(columns)
  pf <- pq$ParquetFile(as.character(path))
  on.exit(pf$close())
  if (is.null(row_groups)) {
    tbl <- pf$read(columns = columns, use_threads = FALSE)
  } else {
    # Parquet groups use zero-based numbering in the file.
    tbl <- pf$read_row_groups(as.list(as.integer(row_groups)), columns = columns,
                              use_threads = FALSE)
  }
  reticulate::py_to_r(tbl$to_pandas(use_threads = FALSE))
}

# Reticulate preserves axis order. A one-dimensional NumPy array is usually
# more convenient as an R vector. No transpose or reduction is performed.
array_from_file <- function(x) {
  dtype <- reticulate::py_to_r(x$dtype$kind)
  if (dtype == "S") x <- x$astype("U")
  value <- reticulate::py_to_r(x)
  if (length(dim(value)) == 1L) value <- as.vector(value)
  value
}

read_npz <- function(path, keys = NULL) {
  np <- reticulate::import("numpy", convert = FALSE)
  archive <- np$load(as.character(path), allow_pickle = FALSE)
  on.exit(archive$close())
  available <- unlist(reticulate::py_to_r(archive$files), use.names = FALSE)
  if (is.null(keys)) keys <- available
  missing <- setdiff(keys, available)
  if (length(missing)) stop("Missing in ", path, " — ", paste(missing, collapse = ", "))
  setNames(lapply(keys, function(k) array_from_file(archive[[k]])), keys)
}

read_npy <- function(path) {
  np <- reticulate::import("numpy", convert = FALSE)
  array_from_file(np$load(as.character(path), allow_pickle = FALSE))
}

# h5py includes the LZF decoder used for the 50 bp signal files.
read_h5 <- function(path, key) {
  h5 <- reticulate::import("h5py", convert = FALSE)
  file <- h5$File(as.character(path), "r")
  on.exit(file$close())
  np <- reticulate::import("numpy", convert = FALSE)
  array_from_file(np$asarray(file[[key]]))
}

# pyBigWig returns every stored run touching [start, end). These are the
# original run endpoints, including any part outside the query interval.
# A run with value zero is distinct from a gap in the record.
read_bigwig <- function(path, chrom, start = 0L, end = NULL) {
  bw <- reticulate::import("pyBigWig", convert = FALSE)$open(as.character(path))
  on.exit(bw$close())
  n <- reticulate::py_to_r(bw$chroms(chrom))
  if (is.null(n)) stop(chrom, " absent in ", path)
  if (is.null(end)) end <- n
  rows <- bw$intervals(chrom, as.integer(start), as.integer(end))
  if (is.null(rows) || inherits(rows, "python.builtin.NoneType")) {
    answer <- data.frame(start = integer(), end = integer(), value = numeric())
  } else {
    np <- reticulate::import("numpy", convert = FALSE)
    a <- reticulate::py_to_r(np$asarray(rows, dtype = "float64"))
    answer <- data.frame(start = as.integer(a[,1]), end = as.integer(a[,2]), value = a[,3])
  }
  attr(answer, "chrom_length") <- n
  answer
}
