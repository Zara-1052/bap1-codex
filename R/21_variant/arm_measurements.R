# 21_variant/arm_measurements.R
# Common calculations for the two flanks of a regulatory element and the
# two adjacent windows in a fixed grid. See sections 21b and 21h.

distance_bands <- data.table::data.table(band = 0:5, lo = c(1L,201L,501L,2001L,5001L,12501L),
                                          hi = c(400L,800L,2000L,5000L,12500L,50000L))
# Match only the explicit single-precision storage steps in the old archive.
# Keep intermediate sums, subsequent summaries and statistical fits in double.
single_precision <- function(x) {
  readBin(writeBin(as.numeric(x), raw(), size = 4L), "numeric", n = length(x), size = 4L)
}

# The data are numeric R columns before encoding. Let PyArrow keep them dense
# on disk without performing assignments or selecting observations.
write_arm_file <- function(table, path, float_columns) {
  pa <- reticulate::import("pyarrow", convert = FALSE)
  pq <- reticulate::import("pyarrow.parquet", convert = FALSE)
  arrays <- lapply(names(table), function(name) {
    v <- table[[name]]
    if (is.factor(v)) v <- as.character(v)
    if (name %in% float_columns) pa$array(v, type = pa$float32()) else pa$array(v)
  })
  encoded <- pa$Table$from_arrays(arrays, names = as.list(names(table)))
  pq$write_table(encoded, path, compression = "zstd")
  invisible(path)
}

# Each requested span is [center - hi, center + hi + 1). Remove a whole
# span if any part crosses a chromosome edge or either assay blacklist.
make_arms <- function(centers, size, blacklist) {
  requests <- rbindlist(lapply(seq_len(nrow(distance_bands)), function(i) {
    d <- distance_bands[i]
    copy(centers)[, .(chrom, reference, center, id, lo = d$lo, hi = d$hi, band = d$band,
                      start = center - d$hi, end = center + d$hi + 1L)]
  }))
  requests[, edge := start < 0L | end > size]
  requests[, masked := FALSE]
  if (nrow(blacklist)) {
    requests[edge == FALSE, masked := overlaps_bed(.SD, blacklist),
             .SDcols = c("chrom","start","end")]
  }
  keep <- requests[!edge & !masked]
  # Matching arm widths are inclusive distances (lo to hi). Neither arm
  # contains the center. Adjacent distance bands can overlap one another.
  left <- keep[, .(chrom, reference, center, id, start = center - hi, end = center - lo + 1L,
                   side = "L", band)]
  right <- keep[, .(chrom, reference, center, id, start = center + lo, end = center + hi + 1L,
                    side = "R", band)]
  stopifnot(all(left$end - left$start == right$end - right$start),
            all((left$start + right$end - 1L) / 2 == left$center))
  arms <- rbind(left, right)
  setorder(arms, band, side, id)
  list(arms = arms, excluded = requests[edge | masked])
}

# Count bases in chunks to avoid storing several chromosome-length integer
# cumulative sums. A boundary at x counts bases before zero-based x.
sequence_composition <- function(sequence, start, end) {
  bytes <- charToRaw(as.character(sequence))
  edges <- c(start, end)
  gc <- ns <- integer(length(edges))
  previous_gc <- previous_ns <- 0L
  step <- 5000000L
  for (first in seq.int(0L, length(bytes) - 1L, by = step)) {
    last <- min(first + step, length(bytes))
    block <- bytes[(first + 1L):last]
    gc_total <- cumsum(block == charToRaw("C") | block == charToRaw("G"))
    n_total <- cumsum(block == charToRaw("N"))
    idx <- which(edges > first & edges <= last)
    gc[idx] <- previous_gc + gc_total[edges[idx] - first]
    ns[idx] <- previous_ns + n_total[edges[idx] - first]
    previous_gc <- previous_gc + tail(gc_total, 1L)
    previous_ns <- previous_ns + tail(n_total, 1L)
  }
  i <- seq_along(start)
  j <- i + length(start)
  data.table::data.table(gc = (gc[j] - gc[i]) / (end - start),
                         ns = (ns[j] - ns[i]) / (end - start))
}

# CpG locations contribute equally. Use identical sites in every pool and
# retain windows with no sites as missing through this measurement step.
arm_cpg <- function(windows, cpg, sample_ids) {
  stopifnot(identical(dimnames(cpg$milli)[[2]], sample_ids))
  all_sites <- site_bounds(cpg$pos, windows$start, windows$end)
  common <- site_bounds(cpg$pos[cpg$common], windows$start, windows$end)
  fractions <- list(nref = all_sites$n, ncg = common$n)
  for (sample in sample_ids) {
    for (mark in c("mc","hmc")) {
      values <- cpg$milli[cpg$common, sample, mark]
      # As in the original float32 archive, first average in thousandths,
      # then convert to percentage points before the second storage step.
      mean_milli <- single_precision(site_mean(values, common))
      fractions[[paste0(sample, "_", mark)]] <- single_precision(mean_milli / 10)
    }
  }
  stopifnot(all(common$n <= all_sites$n))
  as.data.table(fractions)
}
