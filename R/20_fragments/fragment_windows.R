# 20_fragments/fragment_windows.R
# Assign one midpoint per pair. Input must be sorted by chromosome, left,
# span, then minimum mate quality as in section 20b or the public release.

midpoint_filters <- function(f) {
  same_endpoints <- diff(f$left) == 0L & diff(f$span) == 0L
  stopifnot(!is.unsorted(f$left), all(diff(f$mapq)[same_endpoints] >= 0L))
  high <- f$mapq >= 30L
  # The last pair at repeated endpoints has the highest minimum quality.
  single <- high & !c(same_endpoints, FALSE)
  list(proper = rep(TRUE, nrow(f)), q30 = high, unique = single,
       short = single & f$span < 100L,
       nucleosomal = single & f$span >= 100L & f$span < 180L,
       long = single & f$span >= 180L)
}

# Return the number of selected positions per closed interval [left, right].
# Duplicated queries and fragments are intentional and retain their row order.
midpoint_count <- function(positions, left, right) {
  findInterval(right, positions) - findInterval(left - 1L, positions)
}

# Compute all three window sizes within a chromosome. Verify one interval
# per size and selection rule against a direct predicate on the positions.
# NumPy supplies the archived random indices only. All counting is in R.
count_chromosome <- function(f, centers, half_width, chromosome_number) {
  midpoint <- f$left + (f$span - 1L) %/% 2L
  masks <- midpoint_filters(f)
  np <- reticulate::import("numpy", convert = FALSE)
  rng <- np$random$default_rng(as.integer(11406 + chromosome_number - 1L))
  probes <- reticulate::py_to_r(rng$choice(as.integer(length(centers)),
                                         size = as.integer(length(half_width)))) + 1L
  selected <- centers[probes]
  counts <- list()
  for (method in names(masks)) {
    position <- sort.int(as.integer(midpoint[masks[[method]]]), method = "radix")
    for (j in seq_along(half_width)) {
      w <- half_width[j]
      n <- midpoint_count(position, centers - w, centers + w)
      direct <- sum(position >= selected[j] - w & position <= selected[j] + w)
      if (n[probes[j]] != direct) stop("Midpoint count differs at ", selected[j])
      counts[[paste0(method, "_", w)]] <- n
    }
  }
  list(counts = as.data.table(counts), totals = vapply(masks, sum, numeric(1)),
       probes = data.table(chrom = chromosome_number, center = selected, half_width = half_width))
}
