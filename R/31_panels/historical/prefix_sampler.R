# 31_panels/historical/prefix_sampler.R
# Fast R reconstruction of the old regioneR placement for an interval
# data frame erroneously supplied as a genome. Use only for the audit.
# All positions are integer-valued doubles, including the concatenated lengths.

# A column of chromosome prefixes is concatenated into a single coordinate
# range. The original routine used the interval END as a chromosome length,
# ignoring its start. No extra mask was specified inside randomizeRegions.
prefix_index <- function(space) {
    stopifnot(all(space$end <= 2e8), all(space$chrom %in% autosomes))
    limits <- cumsum(as.numeric(space$end))
    list(limits = limits, prior = c(0, head(limits, -1L)), total = tail(limits, 1L),
         offset = (match(space$chrom, autosomes) - 1) * 2e8)
}

# Take a random integer start for each interval, then redraw only the
# intervals crossing a prefix boundary. This preserves the source RNG order.
# A 200 Mb offset separates autosomes for fast interval lookup on mm10.
draw_prefix <- function(index, widths) {
    span <- widths - 1L
    start <- round(runif(length(span)) * (index$total - span))
    prefix <- findInterval(start - 1, index$limits) + 1L
    retry <- which(start + span > index$limits[prefix])
    while (length(retry)) {
        start[retry] <- round(runif(length(retry)) * (index$total - span[retry]))
        prefix[retry] <- findInterval(start[retry] - 1, index$limits) + 1L
        retry <- retry[start[retry] + span[retry] > index$limits[prefix[retry]]]
    }
    # The source returns an inclusive GRanges start. Use a BED start here.
    start - index$prior[prefix] - 1 + index$offset[prefix]
}

# Use sorted, merged targets. An interval is a hit if the first target
# ending after its left edge starts before its right edge.
target_index <- function(target) {
    t <- merge_bed(target)
    offset <- (match(t$chrom, autosomes) - 1) * 2e8
    list(start = c(t$start + offset, Inf), end = t$end + offset)
}
prefix_hits <- function(left, right, target) {
    next_target <- findInterval(left, target$end) + 1L
    sum(target$start[next_target] < right)
}

# Simulated rows are grouped into the original independent RNG streams.
# Physical execution is serial. All targets share each set of placements.
prefix_simulations <- function(widths, space, targets, streams, draws = 10000L, seed = 42L,
                               checkpoint = NULL, completed = 0L) {
    index <- prefix_index(space)
    targets <- lapply(targets, target_index)
    sizes <- rep(draws %/% streams, streams) + (seq_len(streams) <= draws %% streams)
    set.seed(seed)
    seeds <- sample.int(.Machine$integer.max, streams)
    counts <- matrix(0, draws, length(targets), dimnames = list(NULL, names(targets)))
    row <- 0L
    for (j in seq_len(streams)) {
        # Separate random streams allow exact recovery after interruption.
        # A fresh run has completed = 0 and reads no saved draws.
        rows <- row + seq_len(sizes[j])
        if (!is.null(checkpoint)) part <- paste0(checkpoint, "_stream_", j, ".rds")
        if (j <= completed) {
            old <- readRDS(part)
            stopifnot(identical(old$seed, seeds[j]), identical(colnames(old$counts), names(targets)),
                      nrow(old$counts) == sizes[j], !anyNA(old$counts))
            counts[rows, ] <- old$counts
            row <- max(rows)
            next
        }
        set.seed(seeds[j])
        for (i in seq_len(sizes[j])) {
            row <- row + 1L
            left <- draw_prefix(index, widths)
            right <- left + widths
            counts[row, ] <- vapply(targets, function(y) prefix_hits(left, right, y), numeric(1))
        }
        if (!is.null(checkpoint)) {
            saveRDS(list(seed = seeds[j], counts = counts[rows, , drop = FALSE]), part)
            cat("Completed", basename(checkpoint), "stream", j, "of", streams, "\n")
        }
    }
    counts
}
