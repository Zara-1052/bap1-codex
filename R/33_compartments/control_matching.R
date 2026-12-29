# 33_compartments/control_matching.R
# One case can use a control also selected by a different case. Keep all
# repeated indices so each case contributes the same weight to the contrast.
source("shared/formats.R")
source("33_compartments/trajectory_measures.R")

# Match within chromosome on the two selected age means. Compute every
# squared distance in R. Use the original nearest-neighbour routine only
# to reproduce its tie order and check every tied choice in the R matrix.
matched_switches <- function(early, adult, chrom, marked, never, limit = .15) {
    pair_rows <- list()
    for (k in 1:19) {
        q <- which(chrom == k & marked)
        r <- which(chrom == k & never)
        if (!length(q) || !length(r)) next
        distance2 <- outer(early[q], early[r], "-")^2 + outer(adult[q], adult[r], "-")^2
        nearest <- max.col(-distance2, ties.method = "first")
        minimum <- distance2[cbind(seq_along(q), nearest)]
        keep <- minimum < limit^2
        ties <- rowSums(distance2 == minimum)
        first <- nearest
        if (any(keep & ties > 1L)) {
            xy <- cbind(early, adult)
            tree <- reticulate::import("scipy.spatial", convert = FALSE)$cKDTree(xy[r, , drop = FALSE])
            selected <- tree$query(xy[q, , drop = FALSE], k = 1L, distance_upper_bound = limit)
            choice <- as.integer(array_from_file(selected[[1L]])) + 1L
            stopifnot(all((choice <= length(r)) == keep))
            nearest[keep] <- choice[keep]
            stopifnot(all(distance2[cbind(which(keep), nearest[keep])] == minimum[keep]))
        }
        pair_rows[[k]] <- data.table(case = q[keep], comparison = r[nearest[keep]],
               first = r[first[keep]], ties = ties[keep], distance = sqrt(minimum[keep]))
    }
    rbindlist(pair_rows)
}

# Both means at a given age come only from the designated selecting libraries.
# 'both' requires a peak at each age, 'shared' at least one overlapping base.
choose_trajectories <- function(early, adult, d, chromosome, limit) {
    signs <- control_crossings(early, adult)
    both <- d$both
    never <- d$never
    cases <- both & signs$AB
    pool <- never & signs$AB
    pairs <- matched_switches(early, adult, chromosome, cases, pool, limit)
    indices <- list(AB_both = which(cases), AB_exact = which(d$shared & signs$AB),
         AB_never = which(pool), AB_matched = pairs$case, AB_comparator = pairs$comparison,
         AB_difference = pairs$case, BA_both = which(both & signs$BA), BA_never = which(never & signs$BA),
         AA_both = which(both & signs$AA), AA_never = which(never & signs$AA),
         BB_both = which(both & signs$BB), BB_never = which(never & signs$BB))
    stopifnot(all(lengths(indices) > 0), all(chromosome[pairs$case] == chromosome[pairs$comparison]),
              !anyDuplicated(pairs$case), all(pairs$distance < limit))
    list(index = indices, pairs = pairs)
}

# Retain twelve library means on each of three scales. For the paired
# difference subtract the matched never-marked value from the marked value.
trajectory_means <- function(selected, observed, percentile) {
    classes <- names(selected$index)
    metrics <- c("PC1", "rank", "A_fraction")
    result <- array(NA_real_, c(length(classes), 3L, 12L),
                    dimnames = list(class = classes, measure = metrics, library = colnames(observed)))
    for (name in setdiff(classes, "AB_difference")) {
        i <- selected$index[[name]]
        values <- observed[i, , drop = FALSE]
        result[name, "PC1", ] <- colMeans(values)
        result[name, "rank", ] <- colMeans(percentile[i, , drop = FALSE])
        result[name, "A_fraction", ] <- colMeans(values > 0)
    }
    result["AB_difference", , ] <- result["AB_matched", , ] - result["AB_comparator", , ]
    result
}
