# Mean signal over full BED intervals, in the units of the BigWig.
# Include uncovered bases as zero in the numerator and report their
# extent separately. This differs from a mean over covered bases.
source("shared/formats.R")

# Up to each boundary add complete runs plus the covered part of the
# current run. A boundary in a gap includes the whole preceding run.
run_integral <- function(boundary, track, signal) {
    before <- findInterval(boundary, track$start, left.open = TRUE)
    total <- c(0, cumsum(signal * (track$end - track$start)))
    observed <- before > 0L
    n <- before[observed]
    partial <- pmin(track$end[n], boundary[observed]) - track$start[n]
    value <- numeric(length(boundary))
    value[observed] <- total[n] + partial * signal[n]
    value
}

# Assumes the stored runs do not overlap. Read one chromosome at a time
# and place both quantities back in the original query order.
region_signal <- function(regions, path) {
    width <- regions$end - regions$start
    stopifnot(all(width > 0L), all(regions$start >= 0L))
    signal <- fraction <- numeric(nrow(regions))
    for (ch in unique(regions$chrom)) {
        i <- which(regions$chrom == ch)
        track <- read_bigwig(path, ch)
        stopifnot(nrow(track) > 0, max(regions$end[i]) <= attr(track, "chrom_length"),
                  all(is.finite(track$value)), all(track$end > track$start),
                  all(tail(track$start, -1L) >= head(track$end, -1L)))
        mean_in_window <- function(values) {
            left <- run_integral(regions$start[i], track, values)
            right <- run_integral(regions$end[i], track, values)
            (right - left) / width[i]
        }
        signal[i] <- mean_in_window(track$value)
        fraction[i] <- mean_in_window(rep(1, nrow(track)))
    }
    stopifnot(all(fraction >= 0 & fraction <= 1))
    data.table(signal, fraction)
}
