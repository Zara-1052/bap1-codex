# 31_panels/overlap_measures.R
# Effect sizes for tested intervals and a separate null based on label exchange.
# The caller defines the eligible intervals and targets before computing counts.
source("shared/formats.R")

# Replay the original multinomial chromosome draws using its NumPy engine.
# Column j is the multiplicity of chrj in one resampled genome. No resampling
# of individual genes or biological replicates occurs in this comparison.
draw_chromosomes <- function(seed = 8322L, draws = 10000L) {
    np <- reticulate::import("numpy", convert = FALSE)
    random <- np$random$default_rng(as.integer(seed))
    weights <- reticulate::py_to_r(random$multinomial(19L, rep(1 / 19, 19), as.integer(draws)))
    colnames(weights) <- paste0("chr", 1:19)
    stopifnot(all(rowSums(weights) == 19L))
    weights
}

# Split within chromosome into deciles, dropping tied cutpoints. A chromosome
# with only one distinct width has no defined deciles in the original analysis.
width_decile <- function(width) {
    # pandas 2.3.3 passes qcut's linspace through a percentage before
    # percentile interpolation. This matters exactly at a tied endpoint.
    probability <- (0:10 * .1 * 100) / 100
    sorted <- sort(width)
    position <- (length(sorted) - 1) * probability
    lower <- floor(position)
    fraction <- position - lower
    left <- sorted[lower + 1L]
    right <- sorted[pmin(lower + 2L, length(sorted))]
    # NumPy uses the closer endpoint to avoid loss of precision.
    cutpoints <- unique(ifelse(fraction < .5, left + (right - left) * fraction,
                               right - (right - left) * (1 - fraction)))
    if (length(cutpoints) < 2L) return(rep(NA_integer_, length(width)))
    cut(width, breaks = cutpoints, include.lowest = TRUE, labels = FALSE, right = TRUE)
}
by_autosome <- function(values, chromosome) {
    totaled <- rowsum(as.matrix(values), chromosome, reorder = FALSE)
    d <- matrix(0, 19L, ncol(totaled), dimnames = list(paste0("chr", 1:19), colnames(totaled)))
    d[rownames(totaled), ] <- totaled
    d
}
log_odds <- function(hits, n, other_hits, other_n) {
    log2((hits + .5) * (other_n - other_hits + .5) / ((n - hits + .5) * (other_hits + .5)))
}

# For a fixed universe, contrast query members with ALL remaining tested
# intervals, including the opposite direction of change. Range uncertainty
# is the central 95% of the same 10,000 chromosome resamples for every cell.
panel_effect <- function(universe, selected, overlap, weights, match_width = TRUE,
                         ratio_interval = FALSE) {
    stopifnot(length(selected) == nrow(universe), length(overlap) == nrow(universe),
              !anyNA(selected), !anyNA(overlap))
    d <- data.table(chrom = universe$chrom, width = universe$end - universe$start,
                    yes = as.integer(selected & overlap), query = as.integer(selected),
                    alt = as.integer(!selected & overlap), other = as.integer(!selected))
    totals <- by_autosome(d[, .(yes, query, alt, other)], d$chrom)
    all <- colSums(totals)
    boot <- weights %*% totals
    interval <- quantile(log_odds(boot[, 1], boot[, 2], boot[, 3], boot[, 4]),
                         c(.025, .975), names = FALSE)
    result <- data.table(hits = all[1], n = all[2], comparison_hits = all[3], comparison_n = all[4],
        pct = 100 * all[1] / all[2], comparison_pct = 100 * all[3] / all[4],
        log2OR = log_odds(all[1], all[2], all[3], all[4]), lo = interval[1], hi = interval[2])
    if (!match_width) return(result)
    # Within a chromosome and width stratum, the overlap frequency in the
    # other tests predicts the number of overlapped query intervals by chance.
    d[, stratum := width_decile(width), by = chrom]
    strata <- d[!is.na(stratum), .(observed = sum(yes), n = sum(query),
        comparison = sum(alt), m = sum(other)), by = .(chrom, stratum)]
    strata <- strata[n > 0 & m > 0]
    strata[, expected := n * comparison / m]
    matched <- by_autosome(strata[, .(observed, n, expected)], strata$chrom)
    totals <- colSums(matched)
    boot <- weights %*% matched
    ratio <- boot[, 1] / boot[, 3]
    # Early supplementary panels preserve the interval in ratio units because
    # a resample can have no overlaps. The adult audit uses log2 units.
    interval <- quantile(if (ratio_interval) ratio else log2(ratio), c(.025, .975), names = FALSE)
    result[, `:=`(matched_hits = totals[1], matched_n = totals[2], matched_expected = totals[3],
                matched_log2_ratio = log2(totals[1] / totals[3]), matched_lo = interval[1], matched_hi = interval[2])]
    result
}

# Probability under the fixed-label test. Hold the number of successes and
# query size fixed, then compare the observed hit count to million-draw tails.
# Two-sided means doubling the smaller inclusive tail, with a single added
# count for the Monte Carlo version. This differs from a two-sided Fisher P.
label_test <- function(n, observed, N, K, draws = 1000000L) {
    stopifnot(n <= N, K <= N, observed <= n)
    simulated <- rhyper(draws, K, N - K, n)
    expected <- n * K / N
    mu <- mean(simulated)
    sd_null <- sd(simulated)
    empirical <- min(1, (2 * min(sum(simulated >= observed), sum(simulated <= observed)) + 1) / (draws + 1))
    exact <- min(1, 2 * min(phyper(observed, K, N - K, n), phyper(observed - 1, K, N - K, n, lower.tail = FALSE)))
    data.table(n_query = n, n_universe = N, n_target_in_universe = K, observed,
               expected, log2FE = log2(observed / expected),
               log2OR = log_odds(observed, n, K - observed, N - n),
               z = if (sd_null > 0) (observed - mu) / sd_null else 0,
               p_perm = empirical, null_mean = mu,
               direction = if (observed >= expected) "enriched" else "depleted",
               exact_p = exact)
}

# Query and universe can differ in geometry in the historical tables. Keep
# them separate so the inclusion problem can be measured directly.
test_label_family <- function(queries, targets, universe, seed = 42L, draws = 1000000L) {
    set.seed(seed)
    K <- vapply(targets, function(y) sum(hits(universe, y)), integer(1))
    cells <- list()
    for (q in names(queries)) for (t in names(targets)) {
        x <- queries[[q]]
        observed <- sum(hits(x, targets[[t]]))
        cells[[paste(q, t)]] <- cbind(data.table(QuerySet = q, TargetSet = t),
                                     label_test(nrow(x), observed, nrow(universe), K[[t]], draws))
    }
    tab <- rbindlist(cells)
    tab[, padj := p.adjust(p_perm, "BH")]
    tab[, exact_adj := p.adjust(exact_p, "BH")]
    tab
}
