# 41_development/peak_calls.R
# Within a library the best rank is one and the weakest is at least 1/n.
# A zero therefore means no overlapping call. Peak start is inclusive.
peak_calls <- function(sites, peaks) {
  center <- numeric(nrow(sites))
  near <- logical(nrow(sites))
  for (chr in unique(sites$chrom)) {
    at <- which(sites$chrom == chr)
    point <- sites$center[at]
    p <- peaks[peaks$chrom == chr, ]
    if (!nrow(p)) next

    # Enumerate every peak covering the center. For repeated hits use the
    # highest rank, counting each position only once.
    hits <- IRanges::findOverlaps(IRanges::IRanges(point + 1L, width = 1L),
                                  IRanges::IRanges(p$start + 1L, p$end))
    site_id <- S4Vectors::queryHits(hits)
    rank_hit <- p$strength[S4Vectors::subjectHits(hits)]
    best <- order(rank_hit, method = "radix")
    center[at[site_id[best]]] <- rank_hit[best]

    # Cross-check the binary assignment with independent endpoint counts.
    # Starts at or before the rightmost included base contribute. Peaks
    # ending at the leftmost included base have already ended.
    begin <- sort(p$start)
    end <- sort(p$end)
    n <- findInterval(point, begin) - findInterval(point, end)
    stopifnot(all((center[at] > 0) == (n > 0)))
    near[at] <- findInterval(point + 200L, begin) > findInterval(point - 200L, end)
  }
  list(center = float32(center), near = near)
}
