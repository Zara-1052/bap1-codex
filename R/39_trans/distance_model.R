# 39_trans/distance_model.R
# Reconstruct the single-pass FitHiC2 cis curve used in a joint test.
# These cis p-values can alter trans ranks even at fixed trans counts.

# Finish a bin when the running total reaches its share of remaining
# contacts. Never split a measured distance between two bins.
equal_occupancy <- function(d, groups = 100L) {
    x <- copy(d)[order(distance)]
    x[, group := 0L]
    total <- sum(x$contacts)
    remaining <- total
    target <- remaining / groups
    occupied <- 0
    group <- 1L
    membership <- integer(nrow(x))
    for (i in seq_len(nrow(x))) {
        membership[i] <- group
        occupied <- occupied + x$contacts[i]
        remaining <- remaining - x$contacts[i]
        if (occupied >= target) {
            group <- group + 1L
            if (group <= groups) target <- remaining / (groups-group+1L)
            occupied <- 0
        }
    }
    x[, group := membership]
    ranges <- x[,.(upper = max(distance),observed = sum(pairs),reads = sum(contacts)),by = group]
    stopifnot(nrow(ranges)==groups,remaining==0)
    list(lookup = x, groups = ranges)
}

# The source estimates possible counts as the chromosome's number of
# positive-coverage loci minus the lag in 100 kb units. It continues to
# the last genomic coordinate even with internal gaps. Track negative
# terms and the second addition to the testing denominator separately.
installed_grid <- function(bins, groups) {
    n <- nrow(groups)
    possible <- scaled_distance <- numeric(n)
    sizes <- list()
    for (name in sort(unique(bins$chrom))) {
        mid <- bins[chrom == name,mid]
        stopifnot(length(mid) > 0L)
        lag <- 0:floor((max(mid)-50000)/100000)
        distance <- lag * 100000
        pairs <- length(mid) - lag
        group <- pmin(n,findInterval(distance,groups$upper,left.open = TRUE)+1L)
        # Match the installation's chromosome and lag addition order.
        # One unit after integer truncation can change the spline grid.
        for (i in seq_along(group)) {
            j <- group[i]
            possible[j] <- possible[j] + pairs[i]
            scaled_distance[j] <- scaled_distance[j] + (distance[i]/1e6)*pairs[i]
        }
        sizes[[name]] <- data.table(chrom = name,positive = length(mid),last_midpoint = max(mid),
                       negative_terms = sum(pairs < 0), negative_mass = sum(pairs[pairs < 0]),
                       from_grid = sum(pairs),reported = 2*sum(pairs),
                       unordered = length(mid)*(length(mid)+1)/2)
    }
    result <- copy(groups)
    result[, `:=`(possible = possible, center = 1e6*(scaled_distance/possible))]
    list(curve = result,counts = rbindlist(sizes))
}

# As a distinct calculation, enumerate the unordered positive-coverage
# pairs directly. Retain the diagonal because the supplied cis counts do.
# The last short genomic bin contributes its measured midpoint distance.
enumerated_grid <- function(bins, groups) {
    n <- nrow(groups)
    possible <- positions <- numeric(n)
    for (name in sort(unique(bins$chrom))) {
        mid <- bins[chrom == name,mid]
        matrix <- outer(mid,mid,"-")
        distance <- matrix[lower.tri(matrix,diag = TRUE)]
        stopifnot(all(distance>=0))
        group <- pmin(n,findInterval(distance,groups$upper,left.open = TRUE)+1L)
        possible <- possible + tabulate(group,n)
        positions <- positions + weighted_counts(group,distance,n)
    }
    result <- copy(groups)
    result[, `:=`(possible = possible, center = positions/possible)]
    stopifnot(all(result$observed<=result$possible), all(diff(result$center)>0))
    result
}

# FITPACK computes the cubic smoothing spline. The selected smoothing
# criterion, prediction grid and decreasing isotonic projection are here.
# The projection averages adjoining violations with equal distance weights.
decreasing_projection <- function(y) {
    height <- numeric(length(y))
    width <- integer(length(y))
    k <- 0L
    for (v in y) {
        k <- k + 1L
        height[k] <- v
        width[k] <- 1L
        while (k > 1L && height[k-1L] < height[k]) {
            total <- width[k-1L] + width[k]
            height[k-1L] <- (height[k-1L]*width[k-1L] + height[k]*width[k])/total
            width[k-1L] <- total
            k <- k-1L
        }
    }
    rep.int(height[seq_len(k)],width[seq_len(k)])
}
distance_spline <- function(center,probability,observed) {
    x <- sort(unique(observed[observed >= min(center) & observed <= max(center)]))
    stopifnot(length(x) > 0L, all(diff(center)>0), all(probability>0))
    fitpack <- reticulate::import("scipy.interpolate",convert = FALSE)
    fit <- fitpack$UnivariateSpline(center,probability,s = min(probability)^2)
    original <- as.numeric(array_from_file(fit(as.numeric(x))))
    monotone <- decreasing_projection(original)
    stopifnot(all(diff(monotone) <= 0),all(monotone>0))
    data.table(distance = x, prediction = original, prior = monotone)
}
prior_at_distance <- function(spline, distance) {
    # Use the first grid entry at or beyond this separation. Both tails
    # clamp to the nearest fitted endpoint.
    i <- findInterval(distance,spline$distance,left.open = TRUE) + 1L
    spline$prior[pmin(i,nrow(spline))]
}
