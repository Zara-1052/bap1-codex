# 32_promoters/cooler.R
# Read-only HDF5 access shared by the cis map and balancing checks.
# The file stores upper-triangular pixels and zero-based bin numbers.
source("shared/formats.R")

open_cooler <- function(path) {
    h5py <- reticulate::import("h5py", convert = FALSE)
    h5py$File(path, "r")
}

# R specifies the row bounds and columns. h5py decodes a contiguous slice.
cooler_values <- function(dataset, start = 0L, end = NULL) {
    builtin <- reticulate::import_builtins(convert = FALSE)
    interval <- builtin$slice(as.integer(start), if (is.null(end)) NULL else as.integer(end))
    as.vector(reticulate::py_to_r(dataset$`__getitem__`(interval)))
}

cooler_index <- function(map, bin_bp) {
    attr_value <- function(k) reticulate::py_to_r(map$attrs[[k]])
    chromosomes <- cooler_values(map[["chroms/name"]]$asstr())
    lengths <- cooler_values(map[["chroms/length"]])
    offsets <- cooler_values(map[["indexes/chrom_offset"]])
    first_pixel <- cooler_values(map[["indexes/bin1_offset"]])
    stopifnot(attr_value("format") == "HDF5::Cooler", as.integer(attr_value("format-version")) == 3L,
              attr_value("storage-mode") == "symmetric-upper", attr_value("bin-size") == bin_bp,
              reticulate::py_to_r(map[["pixels/count"]]$dtype$kind) %in% c("i", "u"),
              all(diff(offsets) == ceiling(lengths / bin_bp)),
              length(first_pixel) == attr_value("nbins") + 1,
              tail(first_pixel, 1L) == attr_value("nnz"), all(diff(first_pixel) >= 0))
    list(chromosomes = chromosomes, lengths = lengths, offsets = offsets,
         first_pixel = first_pixel, total = attr_value("sum"), source = attr_value("generated-by"))
}

# Read all pixels with left bin in [lo, hi). Confirm the upper triangle
# and sorted, unique bin pairs within the slice before aggregating.
read_pixels <- function(map, index, lo, hi) {
    start <- index$first_pixel[lo + 1L]
    end <- index$first_pixel[hi + 1L]
    a <- as.integer(cooler_values(map[["pixels/bin1_id"]], start, end))
    b <- as.integer(cooler_values(map[["pixels/bin2_id"]], start, end))
    n <- as.integer(cooler_values(map[["pixels/count"]], start, end))
    stopifnot(length(a) == end - start, all(a >= lo & a < hi),
              all(a <= b), all(n > 0), all(diff(a) > 0L | (diff(a) == 0L & diff(b) > 0L)))
    list(a = a, b = b, n = n)
}
