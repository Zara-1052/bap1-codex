# 31_panels/spatial.R
# Assemble the three sets of historical placement tests from their input
# regions. All coordinates use zero-based starts and exclusive right ends.
# The 2026-11-01 query files are already capped and have separate summit BEDs.
source("31_panels/panel_intervals.R")

spatial_inputs <- function(study, mode, root, mask) {
    run <- switch(study, loops = "261101_HM_in_loops", crosswise = "261101_HM_crosswise",
                  K27ac = "261101_H2Aub_crossage", K27me3 = "261101_H2Aub_crossage")
    read_set <- function(name) {
        d <- read_autosomes(file.path(root, run, "beds", paste0(name, ".bed")))
        unmasked(d, mask)
    }
    suffix <- if (mode == "summit") "_summit" else ""
    marks <- c("K27ac", "K27me3", "K119ub", "ATAC")
    changes <- function(names) as.vector(outer(c("_up", "_down"), names, function(a, b) paste0(b, a)))
    footprint <- function(mark) merge_bed(read_set(paste0(mark, "_consensus")))
    if (study %in% c("loops", "crosswise")) {
        names <- changes(marks)
        queries <- setNames(lapply(paste0(names, suffix), read_set), names)
        masks <- setNames(lapply(marks, footprint), marks)
        if (study == "loops") {
            pooled <- merge_bed(rbindlist(masks))
            types <- c("loops_up", "loops_down", "loops_invariant")
            targets <- setNames(lapply(types, read_set), types)
            spaces <- setNames(rep(list(pooled), length(names)), names)
        } else {
            targets <- queries
            spaces <- setNames(masks[sub("_.*", "", names)], names)
        }
    } else {
        # Within a specific chromatin footprint, clip each H2AK119ub set
        # to its intersection first. A clipped fragment is the unit here.
        names <- changes(c("devH2Aub", "P12H2Aub", "adultH2Aub"))
        pool <- footprint(study)
        clip <- function(name) {
            d <- merge_bed(read_set(paste0(name, suffix)))
            as_bed(GenomicRanges::intersect(as_ranges(d), as_ranges(pool)))
        }
        targets <- queries <- setNames(lapply(names, clip), names)
        spaces <- setNames(rep(list(pool), length(names)), names)
    }
    # Original BED import sorted by chromosome name in lexical order.
    order_bed <- function(d) d[order(chrom, start, end)]
    list(queries = lapply(queries, order_bed), spaces = lapply(spaces, order_bed),
         targets = lapply(targets, order_bed))
}

# Each interval of length L contains L - w + 1 legal starts of a width w
# if L >= w. Suffix sums let us evaluate all widths simultaneously. Counts
# can exceed 2^31, so cumulative totals are doubles representing integers.
count_starts <- function(lengths, w, copies = rep(1, length(lengths))) {
    o <- order(lengths)
    size <- as.numeric(lengths[o])
    copies <- as.numeric(copies[o])
    first <- findInterval(w - 1, size) + 1L
    tail_sum <- function(x) c(rev(cumsum(rev(x))), 0)[first]
    tail_sum(size * copies) - (w - 1) * tail_sum(copies)
}

# The old sampler interpreted each endpoint E as a chromosome length. It
# could place a region anywhere in the corresponding chromosome prefix.
# Count starts that miss by decomposing each prefix into gaps between targets.
prefix_probability <- function(space, target, w) {
    b <- merge_bed(target)
    starts <- count_starts(space$end, w)
    gaps <- list()
    for (ch in unique(space$chrom)) {
        ends <- sort(space[chrom == ch, end])
        s <- b[chrom == ch, start]
        e <- c(0, b[chrom == ch, end])
        before <- s - head(e, -1)
        # A complete gap before a target occurs once in every prefix whose
        # endpoint reaches that target. Add the last partial gap separately.
        copies <- length(ends) - findInterval(s - 1L, ends)
        final <- pmax(ends - e[findInterval(ends, s) + 1L], 0)
        gaps[[ch]] <- data.table(width = c(before, final), count = c(copies, rep(1L, length(final))))
    }
    g <- rbindlist(gaps)
    missed <- count_starts(g$width, w, g$count)
    stopifnot(all(starts >= missed), all(starts > 0))
    1 - missed / starts
}

# Legal placements must fit entirely inside one connected footprint interval.
# They miss the target exactly when the interval lies inside a remaining gap.
legal_probability <- function(space, target, w) {
    gaps <- as_bed(GenomicRanges::setdiff(as_ranges(space), as_ranges(target)))
    starts <- count_starts(space$end - space$start, w)
    missed <- count_starts(gaps$end - gaps$start, w)
    stopifnot(all(starts >= missed), all(starts > 0))
    1 - missed / starts
}

# The old colour scale used covered bases after clipping, whereas its stars
# described the number of intersecting intervals. Compute both explicitly.
base_effect <- function(space, query, target) {
    pool <- as_ranges(space)
    x <- GenomicRanges::intersect(as_ranges(query), pool)
    y <- GenomicRanges::intersect(as_ranges(target), pool)
    bp <- function(z) sum(as.numeric(width(z)))
    N <- bp(pool)
    m <- bp(x)
    k <- bp(y)
    a <- bp(GenomicRanges::intersect(x, y))
    expected <- m * k / N
    clip <- function(v) min(10, max(-10, v))
    data.table(log2FE = clip(log2(a / expected)),
               log2OR = clip(log2((a + .5) * (N - m - k + a + .5) / ((m - a + .5) * (k - a + .5)))),
               jaccard = a / (m + k - a), overlap_bp = a, expected_bp = round(expected, 1))
}
