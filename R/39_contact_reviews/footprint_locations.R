# 39_contact_reviews/footprint_locations.R
# Draw one uniformly chosen position in the concatenation, then reject
# it when the full interval would cross a segment boundary. Only rejected
# intervals receive another random number, preserving source query order.
place_query <- function(width, area, cumulative, positions) {
    n <- length(width)
    remaining <- seq_len(n)
    segment <- integer(n)
    start <- numeric(n)
    total <- tail(cumulative,1L)
    while (length(remaining)) {
        draw <- floor(runif(length(remaining)) * total)
        # positions maps each concatenated base to its unique segment.
        # This replaces repeated interval searches on the same boundaries.
        chosen <- positions[draw + 1L]
        left <- area$start[chosen] + draw - cumulative[chosen]
        ok <- left + width[remaining] <= area$end[chosen]
        selected <- remaining[ok]
        segment[selected] <- chosen[ok]
        start[selected] <- left[ok]
        remaining <- remaining[!ok]
    }
    list(segment = segment, start = start)
}

# A 1 Gb offset between chromosomes keeps their nonoverlapping coordinate
# ranges separate. Use doubles, since chromosome 19 exceeds 32-bit integers.
genome_offset <- function(chrom) match(chrom,paste0("chr",1:19)) * 1e9
target_sequences <- function(x) {
    offset <- genome_offset(x$chrom)
    order <- order(offset + x$start)
    list(start = c((offset + x$start)[order],Inf), end = (offset + x$end)[order])
}
placement_counts <- function(draw, width, offsets, targets) {
    left <- offsets[draw$segment] + draw$start
    right <- left + width
    # The first target whose end is strictly beyond the start is the
    # earliest possible hit. Count a query only once across all targets
    # inside each of the six independent classifications.
    vapply(targets, function(target) {
        next_id <- findInterval(left,target$end) + 1L
        sum(right > target$start[next_id])
    }, 1L)
}
