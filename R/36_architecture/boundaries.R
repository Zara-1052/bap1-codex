# 36_architecture/boundaries.R
# Use the recorded worksheet assignment only for the historical comparison.
# The inferred probabilities are never attached by row number after filtering.
s6_coordinates <- function(sheet) {
    copy <- data.table(chrom = sheet[["chromosome"]], start = as.integer(sheet[["start (bp)"]]),
           end = as.integer(sheet[["end (bp)"]]), mid = as.integer(sheet[["center (bp)"]]),
           FDR = sheet[["FDR"]], chi2 = sheet[["chi-squared"]])
    stopifnot(!anyDuplicated(copy, by = c("chrom","start","end")))
    copy
}
stage_probabilities <- function(s6, inferred) {
    if (inferred) {
        d <- s6_coordinates(s6$recovered)
        return(cbind(d, s6$recovered[, .(S1,S2,S3,S4,S5)]))
    }
    d <- s6_coordinates(s6$printed)
    for (key in paste0("S",1:5)) {
        prefix <- paste("cerebellar granule cell stage", key)
        count <- s6$printed[[paste(prefix, "with boundary")]]
        total <- s6$printed[[paste(prefix, "total")]]
        stopifnot(uniqueN(total) == 1L)
        set(d, j = key, value = count / total)
    }
    d
}

# A crossing pixel has one end on either side of the central bin.
# Read the upper triangle at its upstream coordinate and offset.
# Retain the same set of finite pixels in all twelve libraries and
# omit a score if fewer than 80% of possible crossings are available.
insulation <- function(young, adult, k, libraries) {
    n <- dim(young)[1L]
    stopifnot(identical(dim(young), dim(adult)), 2L * k <= dim(young)[2L])
    sums <- matrix(0, n, 12L, dimnames = list(NULL, libraries))
    counts <- integer(n)
    for (left in seq_len(k)) for (right in seq_len(k)) {
        center <- seq.int(1L + left, n - right)
        x <- cbind(young[center - left, left + right, ], adult[center - left, left + right, ])
        ok <- complete.cases(x)
        where <- center[ok]
        sums[where, ] <- sums[where, , drop = FALSE] + x[ok, , drop = FALSE]
        counts[where] <- counts[where] + 1L
    }
    good <- counts >= .8 * k * k
    stopifnot(all(sums[good, ] > 0))
    values <- -log2(sums / ifelse(good, counts, NA_real_))
    list(n = counts, values = values)
}
