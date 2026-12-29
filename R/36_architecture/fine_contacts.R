# 36_architecture/fine_contacts.R
# Remeasure distance bands independently of packed megabase maps. The
# input map is a read-only 100 kb Cooler. A zero-count observation is
# absent from the file but contributes to the set of possible pairs.
source("33_compartments/trans_partners.R")

# Sum an ordered sequence of observations at each megabase endpoint.
# Materialize every group, including those with no qualifying observations.
sum_at_endpoints <- function(megabase, value, n) {
    result <- numeric(n)
    if (length(value)) {
        grouped <- rowsum(value, megabase, reorder = FALSE)
        result[as.integer(rownames(grouped))] <- grouped[, 1L]
    }
    result
}

# A separate pass uses both endpoints of every pixel in three-million
# pixel blocks. Compare partner composition and the long / near ratio
# based on megabase assignments to the packed-map calculation.
coarse_recount <- function(map, bins, index, grid) {
    mb <- bins$mb
    composition <- c(grid$cpg * 1e6, NA_real_)
    n <- length(composition)
    counts <- matrix(0, n, 4L, dimnames = list(NULL, c("pairs","cpg","near","ultra")))
    pixels <- tail(index$first_pixel, 1L)
    for (lo in seq(0, pixels - 1, by = 3000000L)) {
        hi <- min(lo + 3000000L, pixels)
        a <- as.integer(cooler_values(map[["pixels/bin1_id"]], lo, hi)) + 1L
        b <- as.integer(cooler_values(map[["pixels/bin2_id"]], lo, hi)) + 1L
        v <- as.numeric(cooler_values(map[["pixels/count"]], lo, hi))
        for (reverse in c(FALSE, TRUE)) {
            left <- if (reverse) b else a
            right <- if (reverse) a else b
            i <- mb[left]
            j <- mb[right]
            keep <- bins$supported[left] & i != j & is.finite(composition[j])
            counts[, "pairs"] <- counts[, "pairs"] + sum_at_endpoints(i[keep], v[keep], n)
            counts[, "cpg"] <- counts[, "cpg"] + sum_at_endpoints(i[keep], v[keep] * composition[j[keep]], n)
            measured <- bins$supported[left] & bins$supported[right] & i != j
            cis <- measured & bins$chrom[left] == bins$chrom[right]
            near <- cis & abs(i - j) < 10L
            ultra <- cis & abs(i - j) >= 10L
            counts[, "near"] <- counts[, "near"] + sum_at_endpoints(i[near], v[near], n)
            counts[, "ultra"] <- counts[, "ultra"] + sum_at_endpoints(i[ultra], v[ultra], n)
        }
    }
    counts
}

# Read the cis contacts once per chromosome. Keep the native 100 kb
# separation, including offsets shorter than a megabase. The fourth
# version divides observed balanced counts by the chromosome-specific
# mean of all eligible pairs at the same offset, including implicit zeros.
fine_counts <- function(map, bins, index, n) {
    versions <- c("all", "clean", "balanced", "balancedOE")
    bands <- c("near", "ultra", "subMb")
    counts <- array(0, c(n, 4L, 3L), dimnames = list(NULL, versions, bands))
    for (ch in autosomes) {
        h <- match(ch, index$chromosomes)
        lo <- index$offsets[h]
        hi <- index$offsets[h + 1L]
        pixels <- read_pixels(map, index, lo, hi)
        cis <- pixels$b < hi & pixels$a < pixels$b
        left <- pixels$a[cis] + 1L
        right <- pixels$b[cis] + 1L
        value <- as.numeric(pixels$n[cis])
        size <- hi - lo
        all_pairs <- which(upper.tri(matrix(FALSE, size, size)), arr.ind = TRUE)
        stopifnot(all(bins$start[(lo + 1L):hi] == seq(0L, by = 100000L, length.out = size)))
        for (version in versions) {
            keep <- if (version == "all") rep(TRUE, length(left)) else bins$valid[left] & bins$valid[right]
            i <- left[keep]
            j <- right[keep]
            offset <- j - i
            obs <- value[keep]
            if (version %in% c("balanced","balancedOE")) obs <- obs * bins$weight[i] * bins$weight[j]
            if (version == "balancedOE") {
                ok <- bins$valid[lo + all_pairs[, 1L]] & bins$valid[lo + all_pairs[, 2L]]
                possible <- tabulate(all_pairs[ok, 2L] - all_pairs[ok, 1L], nbins = size)
                total <- sum_at_endpoints(offset, obs, size)
                stopifnot(all(possible[offset] > 0), all(total[offset] > 0))
                obs <- obs * possible[offset] / total[offset]
            }
            selected <- list(near = offset >= 10L & offset < 100L,
                             ultra = offset >= 100L, subMb = offset < 10L)
            for (band in bands) {
                use <- selected[[band]]
                for (side in list(i, j)) {
                    endpoint <- bins$mb[side[use]]
                    counts[, version, band] <- counts[, version, band] + sum_at_endpoints(endpoint, obs[use], n)
                }
            }
        }
    }
    counts
}
