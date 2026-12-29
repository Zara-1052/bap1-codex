# 38_gene_contacts/mirror_sites.R
# Match one peak to equally distant CpGs on opposite sides. Input positions
# must be unique, ordered forward-C coordinates on a single chromosome.

# Return indexes into the sorted vector. Choose the lower coordinate for
# an exact distance tie. A match is accepted only when reciprocal.
nearest_CpG <- function(pos, target) {
    i <- findInterval(target, pos)
    left <- pmax(i, 1L)
    right <- pmin(i + 1L, length(pos))
    ifelse(abs(pos[left] - target) <= abs(pos[right] - target), left, right)
}

# Up to one record per eligible peak, focal gene and comparison gene.
# Keep all qualifying sites within the gain, clipped to the focal span.
# Distal CpGs must avoid *every* eligible gain peak and the 2 kb TSS window.
candidate_peaks <- function(sites, genes, peaks, eligible, minimum = 10L,
                            minimum_radius = 5000, maximum_radius = 500000, tolerance = 100) {
    pos <- sites$pos
    gene <- sites$gene
    available <- !sites$Up & sites$dist > 2000L
    reference <- which(available)
    reference_pos <- pos[reference]
    stopifnot(all(diff(pos) > 0), all(gene %in% genes$row_id), all(in_intervals(pos, peaks) == sites$Up))
    peak_limits <- site_bounds(pos, peaks$start, peaks$end)
    gene_limits <- site_bounds(pos, genes$start, genes$end)
    candidates <- list()
    anchors <- 0L
    for (p in which(peak_limits$n >= minimum)) {
        hits <- (peak_limits$left[p] + 1L):peak_limits$right[p]
        for (id in intersect(unique(gene[hits]), eligible)) {
            anchor <- hits[gene[hits] == id]
            if (length(anchor) < minimum) next
            anchors <- anchors + 1L
            center <- sum(pos[anchor]) / length(anchor)
            lower <- max(minimum_radius, max(abs(pos[anchor] - center)) + 1000)
            k <- match(id, genes$row_id)
            body <- (gene_limits$left[k] + 1L):gene_limits$right[k]
            radius <- abs(pos[body] - center)
            same <- body[available[body] & radius >= lower & radius <= maximum_radius]
            if (length(same) < minimum) next
            stopifnot(all(gene[same] == id))
            # Reflection about the mean anchor position determines the
            # requested position. Both reciprocal searches use the same
            # full set of non-gain CpGs before applying partner filters.
            other <- reference[nearest_CpG(reference_pos, 2 * center - pos[same])]
            reverse <- reference[nearest_CpG(reference_pos, 2 * center - pos[other])]
            error <- abs(pos[same] + pos[other] - 2 * center)
            distance <- abs(pos[other] - center)
            matched <- reverse == same & error <= tolerance & gene[other] != id &
                       distance >= lower & distance <= maximum_radius
            for (partner in sort(unique(gene[other[matched]]))) {
                keep <- matched & gene[other] == partner
                n <- sum(keep)
                if (n < minimum) next
                a <- same[keep]
                b <- other[keep]
                stopifnot(!anyDuplicated(a), !anyDuplicated(b), all((pos[a] - center) * (pos[b] - center) < 0))
                candidates[[length(candidates) + 1L]] <- data.table(chrom = peaks$chrom[p],
                    peak = peaks$row_id[p], start = peaks$start[p], end = peaks$end[p],
                    focal = id, other = partner, center = center,
                    score = 2 * n * length(anchor) / (n + length(anchor)),
                    n_pairs = n, n_anchor = length(anchor), anchor = list(anchor), same = list(a), neighbor = list(b))
            }
        }
    }
    list(n = anchors, rows = rbindlist(candidates))
}

# A large anchor and many reflected pairs both help. Rank the candidates
# by their harmonic mean, then start, focal ID and partner ID. Each gene
# may be used once in either role. A peak may also be used only once.
select_mirrors <- function(candidates) {
    x <- candidates[order(-score, start, focal, other)]
    used_gene <- logical(1L + max(x$focal, x$other))
    used_peak <- logical(1L + max(x$peak))
    selected <- logical(nrow(x))
    for (i in seq_len(nrow(x))) {
        genes <- 1L + c(x$focal[i], x$other[i])
        peak <- 1L + x$peak[i]
        if (any(used_gene[genes]) || used_peak[peak]) next
        selected[i] <- TRUE
        used_gene[genes] <- TRUE
        used_peak[peak] <- TRUE
    }
    x[, priority := .I]
    x[, kept := selected]
    x
}
