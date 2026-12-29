# 36_architecture/megabases.R
# Megabase labels use zero-based indices from the Tan atlas. Convert once
# when indexing an R vector. A point on the midpoint boundary belongs on
# the right, including a point in a final partial megabase.
megabase_index <- function(chrom, pos, grid) {
    first <- grid[center == 0, .(chrom, idx)]
    offset <- first$idx[match(chrom, first$chrom)]
    idx <- offset + as.integer((pos + 500000) %/% 1000000)
    k <- which(!is.na(idx))
    bad <- which(pos[k] < 0 | is.na(grid$chrom[idx[k] + 1L]) | grid$chrom[idx[k] + 1L] != chrom[k])
    if (length(bad)) {
        i <- k[bad[1L]]
        stop("Outside the atlas grid at ", chrom[i], " ", pos[i])
    }
    idx
}

# The upper triangle in R column order is the lower triangle in row order.
# Store the diagonal once so a contact contributes once to library depth.
contact_cell <- function(a, b) {
    right <- pmax.int(a, b)
    as.integer(right * (right + 1) / 2 + pmin.int(a, b) + 1)
}
unpack_map <- function(packed, n) {
    stopifnot(length(packed) == n * (n + 1) / 2)
    counts <- matrix(0, n, n)
    counts[upper.tri(counts, diag = TRUE)] <- packed
    counts[lower.tri(counts)] <- t(counts)[lower.tri(counts)]
    counts
}
