# 66_noncg/pilot_windows.R
# Each named zone has up to two disjoint half-open intervals.
source("66_noncg/pilot_sites.R")
pilot_zones <- c("core","adjacent1","near1to5","local5to20","mid20to50","far50to100","center1","summit1")
all_zones <- c(pilot_zones, "left1bp")
pilot_boundaries <- function(regions, size) {
    start <- as.integer(regions$start)
    end <- as.integer(regions$end)
    middle <- as.integer(regions$center0)
    summit <- as.integer(regions$summit0)
    summit[is.na(summit)] <- -1000L
    # Clamp bounds to the chromosome. An absent summit then gives an
    # empty window. The zero-length second interval contributes nothing.
    window <- function(a, b, c = 0L, d = 0L) {
        core <- cbind(a,b,c,d)
        core[] <- pmax.int(0L, pmin.int(as.integer(size), core))
        stopifnot(all(core[, 1] <= core[, 2]), all(core[, 3] <= core[, 4]))
        core
    }
    ring <- function(lo, hi) window(start - hi, start - lo, end + lo, end + hi)
    list(core = window(start, end),
         adjacent1 = ring(0L, 1000L), near1to5 = ring(1000L, 5000L), local5to20 = ring(5000L, 20000L),
         mid20to50 = ring(20000L, 50000L), far50to100 = ring(50000L, 100000L),
         center1 = window(middle - 500L, middle + 500L), summit1 = window(summit - 500L, summit + 500L),
         left1bp = window(start - 1L, start))
}

# Give each observed position a single interval between consecutive cuts.
# All non-CG contexts in this function are strand oriented. A valid
# measurement of zero counts toward n but does not add to the sum m.
site_prefix <- function(x, boundaries) {
    n <- length(boundaries) - 1L
    bins <- findInterval(x$p, boundaries)
    stopifnot(all(bins >= 1L & bins <= n))
    columns <- match(x$c, context_codes)
    cell <- bins + n * (columns - 1L)
    values <- matrix(tabulate(cell, n * length(context_codes)), nrow = n)
    stopifnot(sum(values) == length(x$p) - sum(x$c == 16L))
    positive <- which(x$v > 0 & !is.na(cell))
    amount <- matrix(0, nrow = n, ncol = length(context_codes))
    if (length(positive)) {
        subtotals <- rowsum(x$v[positive], cell[positive], reorder = FALSE)
        amount[as.integer(rownames(subtotals))] <- subtotals[, 1L]
    }
    stopifnot(all(amount >= 0), all(amount <= values))
    # Cumulative double-precision addition follows the original genomic
    # order. Keep the zero row at the beginning for left-edge subtraction.
    np <- reticulate::import("numpy", convert = FALSE)
    sums <- array_from_file(np$cumsum(np$array(amount), axis = 0L, dtype = "float64"))
    count <- rbind(0L, apply(values, 2L, cumsum))
    stopifnot(max(abs(sums[n, ] - colSums(amount))) <= 1e-7)
    list(n = count, m = rbind(0, sums))
}
window_difference <- function(cumulative, rows) {
    left <- cumulative[rows[, 2], , drop = FALSE] - cumulative[rows[, 1], , drop = FALSE]
    right <- cumulative[rows[, 4], , drop = FALSE] - cumulative[rows[, 3], , drop = FALSE]
    result <- left + right
    colnames(result) <- context_names
    result
}

# Independently rescan all positions in one selected window. Include a
# CpG or incomplete reference context in neither the sums nor the counts.
count_direct <- function(x, bounds) {
    cut <- findInterval(bounds, x$p, left.open = TRUE)
    range <- function(i, j) if (i == j) integer() else (i + 1L):j
    rows <- c(range(cut[1], cut[2]), range(cut[3], cut[4]))
    code <- match(x$c[rows], context_codes)
    value <- x$v[rows]
    list(n = tabulate(code, length(context_names)),
         m = vapply(seq_along(context_names), function(j) sum(value[which(code == j)]), 0))
}

# Chunked HDF5 arrays keep experiment and context in named dimensions.
# Row IDs remain zero-based for direct joins to the laboratory release.
write_region_matrix <- function(file, key, value, type) {
    np <- reticulate::import("numpy", convert = FALSE)
    file$create_dataset(key, data = np$ascontiguousarray(value, dtype = type),
                        compression = "gzip", compression_opts = 1L, shuffle = TRUE)
    invisible(NULL)
}
read_region_matrix <- function(file, key) {
    np <- reticulate::import("numpy", convert = FALSE)
    array_from_file(np$asarray(file[[key]]))
}
region_file <- function(chromosome) file.path("66_noncg/windows", paste0(chromosome, ".h5"))
