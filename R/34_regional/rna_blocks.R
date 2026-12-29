# 34_regional/rna_blocks.R
# Assign fragments directly from STAR BAM alignments. The input libraries
# contain mapped pairs with NH tags. For these files, the two read ends of
# each reported alignment occupy the same chromosome.
suppressPackageStartupMessages({
    library(Rsamtools)
    library(GenomicAlignments)
    library(data.table)
})
setDTthreads(1L)

# Return one row per alignment, keeping flag and mate fields through pairing.
read_chromosome <- function(path, chromosome, bp) {
    where <- GRanges(chromosome, IRanges(1L, bp))
    fields <- ScanBamParam(which = where,
        what = c("qname", "flag", "pos", "mapq", "cigar", "mrnm", "mpos"), tag = c("NH", "HI"))
    reads <- scanBam(path, param = fields)[[1L]]
    data.table(fragment = reads$qname, flag = reads$flag, start = reads$pos, quality = reads$mapq,
               cigar = reads$cigar, mate_chr = as.character(reads$mrnm), mate_start = reads$mpos,
               alignments = reads$tag$NH, alignment_id = reads$tag$HI)
}

# For each candidate bin compute the matched bases of the two ends.
# Using only aligned blocks avoids assigning RNA to a skipped intron.
# Input positions are one-based and inclusive. Bin identifiers start at zero.
count_overlaps <- function(reads, bin_bp, merge_mates = TRUE) {
    blocks <- cigarRangesAlongReferenceSpace(reads$cigar, pos = reads$start,
        ops = c("M", "=", "X"), drop.empty.ranges = TRUE)
    positions <- unlist(blocks, use.names = FALSE)
    d <- data.table(pair = rep(reads$pair, elementNROWS(blocks)),
                    first = start(positions) - 1L, last = end(positions) - 1L)
    # A length tie can still be resolved if both mates support just one
    # of the tied bins. Count the distinct contributing read ends first.
    d[, mate := rep(bitwAnd(reads$flag, 64L) != 0L, elementNROWS(blocks))]
    support <- unique(rbind(d[, .(pair, bin = first %/% bin_bp, mate)],
                            d[, .(pair, bin = last %/% bin_bp, mate)]))[, .(ends = .N), by = .(pair, bin)]
    if (merge_mates) {
        # Remove the portion already contributed by the other read.
        setorder(d, pair, first, last)
        d[, first := pmax(first, shift(cummax(last), fill = -1L) + 1L), by = pair]
        d <- d[first <= last]
    }
    d[, lo := first %/% bin_bp]
    d[, hi := last %/% bin_bp]
    stopifnot(all(d$hi - d$lo <= 1L))
    left <- d[, .(pair, bin = lo, overlap = pmin(last + 1L, (lo + 1L) * bin_bp) - first)]
    right <- d[hi > lo, .(pair, bin = hi, overlap = last + 1L - hi * bin_bp)]
    per_bin <- rbind(left, right)[, .(bp = sum(overlap)), by = .(pair, bin)]
    per_bin <- merge(per_bin, support, by = c("pair", "bin"))
    per_bin[, longest := bp == max(bp), by = pair]
    winners <- per_bin[longest == TRUE, .(bin = bin[which.max(ends)], top = bp[1],
        length_ties = .N, ties = sum(ends == max(ends))), by = pair]
    list(scores = per_bin, winners = winners)
}

# Most fragments stay in a single bin. Resolve the uncommon boundary cases
# from the full CIGAR strings, without filling unaligned spans between mates.
assign_fragments <- function(reads, chromosome, bp, bin_bp = 25000L, mapq = 30L) {
    invalid <- reads[bitwAnd(flag, 1L) == 0L | bitwAnd(flag, 12L) != 0L |
                     mate_chr != chromosome | is.na(alignments)]
    if (nrow(invalid)) { print(invalid[1, .(flag, start, cigar, quality, mate_chr, mate_start, alignments)]); stop("Unexpected alignment class") }
    multimapped <- sum(reads$alignments > 1L) / 2L
    unique_pairs <- reads[alignments == 1L]
    left <- unique_pairs[bitwAnd(flag, 64L) != 0L]
    right <- unique_pairs[bitwAnd(flag, 128L) != 0L]
    stopifnot(nrow(left) == nrow(right), !anyDuplicated(left$fragment), !anyDuplicated(right$fragment))
    right <- right[match(left$fragment, right$fragment)]
    stopifnot(all(left$mate_start == right$start), all(right$mate_start == left$start))
    good <- pmax(left$quality, right$quality) >= mapq
    starts <- pmin(left$start, right$start)
    ends <- pmax(left$start + cigarWidthAlongReferenceSpace(left$cigar),
                 right$start + cigarWidthAlongReferenceSpace(right$cigar)) - 1L
    first_bin <- (starts - 1L) %/% bin_bp
    last_bin <- (ends - 1L) %/% bin_bp
    single <- good & first_bin == last_bin
    window_counts <- tabulate(first_bin[single] + 1L, nbins = ceiling(bp / bin_bp))
    crossing <- which(good & first_bin != last_bin)
    subset <- rbind(left[crossing], right[crossing])
    subset[, pair := rep(crossing, times = 2L)]
    if (length(crossing)) {
        result <- count_overlaps(subset, bin_bp)
        stopifnot(nrow(result$winners) == length(crossing))
        assigned <- result$winners[ties == 1L]
        window_counts <- window_counts + tabulate(assigned$bin + 1L, nbins = length(window_counts))
        ties <- sum(result$winners$ties > 1L)
    } else {
        ties <- 0L
        result <- NULL
    }
    stopifnot(sum(window_counts) + ties + sum(!good) + multimapped == nrow(reads) / 2)
    list(counts = window_counts, multimapped = multimapped, low_mapq = sum(!good),
         ties = ties, boundary = length(crossing), blocks = result, crossing = subset)
}
