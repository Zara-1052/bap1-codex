# 31_panels/panel_intervals.R
# Conversions used throughout the manuscript comparisons. Every returned
# interval is mm10 with a zero-based, half-open [start, end) key.
suppressPackageStartupMessages({
    library(data.table)
    library(GenomicRanges)
})
setDTthreads(1L)
bed_key <- c("chrom", "start", "end")
autosomes <- paste0("chr", 1:19)

read_autosomes <- function(file) {
    x <- fread(file, header = FALSE, select = 1:3, col.names = bed_key)
    x <- x[chrom %in% autosomes]
    invalid <- x[start < 0 | end <= start | is.na(start) | is.na(end)]
    if (nrow(invalid)) { print(invalid[1]); stop("Invalid interval in ", file) }
    x
}
as_ranges <- function(x) {
    GRanges(factor(x$chrom, levels = autosomes), IRanges(x$start + 1L, x$end))
}
as_bed <- function(g) {
    data.table(chrom = as.character(seqnames(g)), start = start(g) - 1L, end = end(g))
}
merge_bed <- function(x) as_bed(GenomicRanges::reduce(as_ranges(x)))
hits <- function(x, y) overlapsAny(as_ranges(x), as_ranges(y))
unmasked <- function(x, mask) x[!hits(x, mask)]
same_interval <- function(x, y) {
    stopifnot(!anyDuplicated(y, by = bed_key))
    !is.na(y[x, on = bed_key, which = TRUE])
}

# Return one record per test, keeping its sign even if other tests have
# identical annotation windows. The uncapped and capped geometries are
# defined from inclusive peak columns. The archive omitted the first base.
peak_regions <- function(x, shape = "full", cap_bp = 10000L) {
    stopifnot(shape %in% c("full", "cap", "archive_cap", "archive_full", "summit"))
    shift <- if (shape %in% c("archive_cap", "archive_full")) 0L else 1L
    chrom <- x$Peak_Chr
    start <- x$Peak_Start - shift
    end <- x$Peak_End
    if ("Summit_Start" %in% names(x)) {
        summit_chr <- x$Summit_Chr
        summit_start <- x$Summit_Start
        summit_end <- x$Summit_End
    } else {
        summit_chr <- x$seqnames
        summit_start <- x$start
        summit_end <- x$end
    }
    if (shape == "summit") {
        stopifnot(!anyNA(summit_start), !anyNA(summit_end), all(chrom == summit_chr))
        start <- summit_start - 1L
        end <- summit_end
    }
    if (shape %in% c("cap", "archive_cap")) {
        internal <- !is.na(summit_start) & !is.na(summit_end) & !is.na(summit_chr) &
                    summit_chr == chrom & summit_start >= x$Peak_Start & summit_end <= x$Peak_End
        center <- ifelse(internal, (summit_start + summit_end) %/% 2L - shift, (start + end) %/% 2L)
        broad <- (end - start) > cap_bp
        start[broad] <- center[broad] - cap_bp / 2L
        end[broad] <- center[broad] + cap_bp / 2L
    }
    stopifnot(all(end > start), all(start >= 0), all(chrom %in% autosomes))
    data.table(chrom, start, end, up = x$sign == 1L, down = x$sign == -1L, source_row = x$source_row)
}

# A physical arm may be shared by several loops. Each status is a separate
# indicator, so an anchor shared by a gain and a loss can enter both groups.
unique_arms <- function(pairs, mask, mask_before_merge = TRUE) {
    d <- rbind(pairs[, .(chrom = chr1, start = start1, end = end1, direction)],
               pairs[, .(chrom = chr2, start = start2, end = end2, direction)])
    if (mask_before_merge) d <- unmasked(d, mask)
    d[, .(up = any(direction == "up_in_mutant"), down = any(direction == "down_in_mutant"),
           invariant = any(direction == "non_significant")), by = .(chrom, start, end)]
}
arm_targets <- function(arms) {
    list(loops_up = merge_bed(arms[up == TRUE]), loops_down = merge_bed(arms[down == TRUE]),
         loops_invariant = merge_bed(arms[invariant == TRUE]))
}
