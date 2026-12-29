# 37_nuclear/heldout_libraries.R
# Separate the libraries used to match sites from those used to assess
# mutant effects. Chromatin and DNA split independently.

# Within each site, average control libraries from one collection half.
# Include DNA from two control pools, one per sex and age, in the chosen
# DNA half. Return the names of all added terms, in model input order.
baseline_terms <- function(sites, protein, dna, table, chrom_half, dna_half) {
    selected <- table[condition == "ctrl" & arm == chrom_half]
    groups <- unique(selected[, .(stage, mark)])[order(stage, mark)]
    result <- copy(sites)
    tracks <- levels <- character()
    for (i in seq_len(nrow(groups))) {
        cohort <- groups$stage[i]
        assay <- groups$mark[i]
        columns <- selected[stage == cohort & mark == assay, track]
        name <- paste("lab", cohort, assay, sep = "_")
        # Preserve the order of the two or three inputs before logging.
        average <- Reduce("+", as.list(as.data.frame(protein[, columns, drop = FALSE]))) / length(columns)
        result[, (name) := history_log2(average + .25)]
        tracks <- c(tracks, name)
    }
    for (stage in c("P12", "adult")) {
        index <- if (stage == "P12") 0L else 8L
        controls <- index + dna_half + c(1L, 3L)
        for (endpoint in c("core_mc", "core_hmc", "flank_mc", "flank_hmc")) {
            name <- paste("lab", stage, endpoint, sep = "_")
            result[, (name) := rowMeans(dna[[endpoint]][, controls, drop = FALSE])]
            levels <- c(levels, name)
        }
    }
    stopifnot(length(tracks) == 7L, length(levels) == 8L)
    list(data = result, chromatin = tracks, dna = levels)
}

# After matching, use only the other collection half in each assay.
# Every held-out DNA comparison uses both sexes and both genotypes.
heldout_measurements <- function(table, pools, protein, dna, a, b, chrom_half, dna_half) {
    test <- table[arm == 1L - chrom_half]
    assay <- test[, .(stage, mark, track, condition)]
    x <- protein[, assay$track, drop = FALSE]
    assay[, c("high", "low") := .(as.vector(crossprod(a, x)), as.vector(crossprod(b, x)))]
    assay[, c("measurement", "method") := .(log2(high / low), "ratio")]
    log_scale <- copy(assay)
    log_scale[, c("measurement", "method") := .(as.vector(crossprod(a - b, log2(x + .25))), "average_log")]
    rows <- list(assay, log_scale)
    for (cohort in c("P12", "adult")) {
        offset <- if (cohort == "P12") 0L else 8L
        selected <- offset + c(2L, 4L, 6L, 8L) - dna_half
        stopifnot(all(pools$stage[selected] == cohort),
                  identical(pools$condition[selected], c("control", "control", "mutant", "mutant")))
        for (endpoint in names(dna)) {
            x <- dna[[endpoint]][, selected, drop = FALSE]
            high <- as.vector(crossprod(a, x))
            low <- as.vector(crossprod(b, x))
            rows[[length(rows) + 1L]] <- data.table(stage = cohort, mark = endpoint,
                track = pools$sample_id[selected], condition = rep(c("ctrl", "mut"), each = 2L),
                high, low, measurement = high - low, method = "mean")
        }
    }
    rbindlist(rows)
}
