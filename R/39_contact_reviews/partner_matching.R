# 39_contact_reviews/partner_matching.R
# Find opposing partner preferences within a fixed gene context. Internal
# row numbers are one-based. The original exported triple key starts at 0.

# Match identical centers to positions selected at separations differing
# by 5 or 10 kb. Greedily accept shorter mismatches, breaking ties on the
# same-favored separation then on the two original row numbers.
nearby_lags <- function(d, vote) {
    table <- d[, .(chrom_id, focal, partner, center, steps, index = .I)]
    a <- table[vote == 1L]
    b <- table[vote == -1L]
    setnames(a, "index", "i")
    setnames(b, "index", "j")
    key <- c("chrom_id", "focal", "partner", "center", "steps")
    stopifnot(!anyDuplicated(a, by = key), !anyDuplicated(b, by = key))
    possible <- lapply(c(1L, -1L, 2L, -2L), function(shift) {
        alternate <- copy(b)
        alternate[, steps := steps + shift]
        found <- merge(a, alternate, by = key, sort = FALSE)
        found[, .(i, j, steps, gap = abs(shift))]
    })
    options <- rbindlist(possible)[order(gap, steps, i, j)]
    keep <- integer(nrow(d))
    selected <- logical(nrow(options))
    for (k in seq_len(nrow(options))) {
        i <- options$i[k]
        j <- options$j[k]
        if (keep[i] != 0L || keep[j] != 0L) next
        keep[i] <- 1L
        keep[j] <- -1L
        selected[k] <- TRUE
    }
    options[, kept := selected]
    list(votes = keep, pairs = options)
}

# Count eligible positions by focal gene, matching stratum and arm.
# For each focal gene, give each stratum equal weight on each side.
# Multiplicity of positions within the stratum then divides this mass.
match_contacts <- function(d, rule, vote) {
    fields <- "focal"
    if (rule != "unmatched") fields <- c(fields, "partner")
    if (rule == "lag") fields <- c(fields, "steps")
    if (rule %in% c("center", "near")) fields <- c(fields, "center")
    alternatives <- NULL
    if (rule == "near") {
        neighborhood <- nearby_lags(d, vote)
        vote <- neighborhood$votes
        alternatives <- neighborhood$pairs
    }
    grouped <- copy(d[, ..fields])
    grouped[, row := .I]
    grouped[, arm := vote]
    grouped <- grouped[arm != 0]
    if (!nrow(grouped)) return(list(arms = NULL, alternatives = alternatives))
    grouped[, stratum := .GRP, by = fields]
    if (rule != "unmatched") {
        grouped[, both := min(arm) < 0L & max(arm) > 0L, by = stratum]
        grouped <- grouped[both == TRUE]
    }
    if (!nrow(grouped)) return(list(arms = NULL, alternatives = alternatives))
    grouped[, n_bin := .N, by = .(stratum, arm)]
    grouped[, n_group := uniqueN(stratum), by = .(focal, arm)]
    grouped[, weight := 1 / (n_bin * n_group)]
    arms <- list(same = grouped[arm == 1L], other = grouped[arm == -1L])
    for (side in arms) stopifnot(all(abs(side[, sum(weight), by = focal]$V1 - 1) < 1e-10))
    if (rule != "unmatched") {
        for (key in fields) {
            a <- arms$same[, .(weight = sum(weight)), by = key]
            b <- arms$other[, .(weight = sum(weight)), by = key]
            setorderv(a, key)
            setorderv(b, key)
            stopifnot(identical(a[[key]], b[[key]]), all(abs(a$weight - b$weight) < 1e-10))
        }
    }
    list(arms = arms, alternatives = alternatives)
}

# Whole-sample weighted ranks stay fixed during these omissions. Keep
# the two contact choices paired throughout, even when counts differ.
fixed_statistics <- function(values, weights, chromosome) {
    ranked <- apply(values, 2, review_rank, weight = weights)
    error <- abs(values[, 1] - values[, 3]) - abs(values[, 1] - values[, 2])
    terms <- function(x) cbind(x, x^2, x[, 1] * x[, 2], x[, 1] * x[, 3])
    covariates <- cbind(1, .5 + .5 * sign(error), error, terms(ranked), terms(values))
    subtotal <- rowsum(covariates * weights, chromosome)
    total <- colSums(subtotal)
    result <- rbind(total, -sweep(subtotal, 2, total, "-"))
    mean <- result / result[, 1]
    correlations <- function(columns) {
        x <- mean[, columns]
        sd <- sqrt(x[, 4:6] - x[, 1:3]^2)
        covariance <- x[, 7:8] - x[, 1] * x[, 2:3]
        pair <- covariance / (sd[, 1] * sd[, 2:3])
        scaled <- (covariance[, 1] - covariance[, 2]) / (sd[, 1] * sqrt(rowMeans(sd[, 2:3]^2)))
        cbind(same = pair[, 1], other = pair[, 2], gap = pair[, 1] - pair[, 2], scaled = scaled)
    }
    ranks <- correlations(4:11)
    data <- correlations(12:19)
    colnames(ranks) <- paste0("rho_", colnames(ranks))
    colnames(data) <- paste0("r_", colnames(data))
    cbind(closer = mean[, 2], abs_gap = mean[, 3], ranks, data)
}

# Weighted rank correlations with a newly determined CDF in each omission.
# The six vectors pair focal batch 1 with partner batch 2, then the reverse.
rerank_one <- function(values, weights, chromosome) {
    groups <- lapply(1:3, function(j) match(values[, j], sort(unique(values[, j]))))
    mass <- lapply(groups, function(index) as.vector(rowsum(weights, index)))
    vapply(0:19, function(ch) {
        retained <- chromosome != ch
        w <- weights * retained
        ranks <- matrix(NA_real_, nrow(values), 3)
        for (j in 1:3) {
            group <- groups[[j]]
            tally <- mass[[j]]
            if (ch != 0L) {
                excluded <- rowsum(weights[!retained], group[!retained], reorder = FALSE)
                i <- as.integer(rownames(excluded))
                tally[i] <- tally[i] - excluded[, 1]
            }
            cdf <- (cumsum(tally) - .5 * tally) / sum(tally)
            ranks[, j] <- cdf[group]
            if (ch %in% c(0L, 3L, 17L)) {
                direct <- review_rank(values[retained, j], weights[retained])
                stopifnot(max(abs(ranks[retained, j] - direct)) < 1e-9)
            }
        }
        centered <- sweep(ranks, 2L, colSums(ranks * w) / sum(w), "-")
        covariance <- crossprod(centered * w, centered) / sum(w)
        r <- covariance[1, 2:3] / sqrt(covariance[1, 1] * diag(covariance)[2:3])
        r[1] - r[2]
    }, numeric(1))
}
review_interval <- function(values) {
    k <- length(values) - 1L
    omitted <- values[-1]
    width <- qt(.975, k - 1L) * sqrt((k - 1) * mean((omitted - mean(omitted))^2))
    unname(c(values[1], values[1] - width, values[1] + width))
}
