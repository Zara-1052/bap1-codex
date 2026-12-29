# 39_contact_reviews/library_preferences.R
# Sample order for the three contrasts in this review. Adult comes first.
# Leave-one-library extremes and 3-of-6 assignments use only the groups
# that enter the chosen contrast.
source("39_contact_reviews/histone_panels.R")
review_samples <- paste(rep(c("adult","P13"),each = 6L), rep(c("ctrl","mut"),each = 3L),
                        paste0("M",1:3), sep = "_")
review_changes <- rbind(adult = c(-1,1,0,0), P13 = c(0,0,-1,1), adult_minus_P13 = c(-1,1,1,-1))
measures <- c("enrichment","margins","preference")
bands <- c("short","middle","long","trans")
review_panels <- c("hub","ordinary","hub_ring","hub_joint","ac_top","hub_nohox","early_hub")

# Calculate the three log ratios AFTER summing whole chromosome blocks.
# O/U decomposes into O/M times M/U. Missing or zero denominators would
# break this identity and require a new interpretation.
contact_ratios <- function(x) {
    bad <- which(!is.finite(x$observed + x$uniform + x$conditional) |
       x$observed <= 0 | x$uniform <= 0 | x$conditional <= 0 | x$n_pairs <= 0)
    if (length(bad)) { print(x[bad[1]]); stop("Unsupported contact ratio") }
    x[, `:=`(enrichment = log2(observed / uniform), margins = log2(conditional / uniform),
             preference = log2(observed / conditional))]
    stopifnot(max(abs(x$enrichment - x$margins - x$preference)) < 1e-12)
    x
}

library_means <- function(values) {
    stopifnot(ncol(values) == 12L, all(is.finite(values)))
    vapply(0:3, function(group) rowMeans(values[, 3L * group + 1:3, drop = FALSE]), numeric(nrow(values)))
}

# Input is one row per comparison with columns in review_samples order.
# Within each age estimate mutant minus control. The age interaction
# compares two such differences without reassigning animals across ages.
library_comparison <- function(values, comparison) {
    stopifnot(identical(colnames(values), review_samples))
    coefficient <- review_changes[comparison, ]
    means <- library_means(values)
    variance <- vapply(0:3, function(k) {
        group <- values[, 3L * k + 1:3, drop = FALSE]
        rowSums((group - means[, k+1L])^2) / (3 * 2)
    }, numeric(nrow(values)))
    delta <- drop(means %*% coefficient)
    var <- drop(variance %*% coefficient^2)
    df <- var^2 / drop(variance^2 %*% (coefficient^4 / 2))
    half <- qt(.975, df) * sqrt(var)
    stopifnot(all(is.finite(half)))
    omitted <- list()
    for (group in which(coefficient != 0)) {
        ids <- 3L * (group - 1L) + 1:3
        for (id in ids) {
            keep <- setdiff(ids, id)
            other <- rowMeans(values[, keep, drop = FALSE])
            omitted[[review_samples[id]]] <- delta + coefficient[group] * (other - means[, group])
        }
    }
    without <- do.call(cbind, omitted)
    if (comparison == "adult_minus_P13") {
        p <- rep(NA_real_, length(delta))
        ctrl <- means[,1L] - means[,3L]
        mut <- means[,2L] - means[,4L]
    } else {
        start <- if (comparison == "adult") 0L else 6L
        labels <- combn(6,3)
        weights <- vapply(seq_len(ncol(labels)), function(j) {
            ifelse(1:6 %in% labels[, j], 1/3, -1/3)
        }, numeric(6L))
        alternatives <- values[, start + 1:6, drop = FALSE] %*% weights
        p <- rowMeans(abs(alternatives) >= abs(delta) - 1e-12)
        ctrl <- means[, 1L + start/3]
        mut <- means[, 2L + start/3]
    }
    stopifnot(max(abs(mut - ctrl - delta)) < 1e-12)
    pct <- function(x) 100 * expm1(log(2) * x)
    data.table(comparison, ctrl_log2 = ctrl, mut_log2 = mut, delta_log2 = delta,
         lo = delta - half, hi = delta + half, pct = pct(delta),
         pct_lo = pct(delta - half), pct_hi = pct(delta + half), df,
         two_sided_fraction = p, leave_lib_min = apply(without,1,min), leave_lib_max = apply(without,1,max))
}

# From one measurement per library, retain membership in the same
# biological cohort when recomputing the effect in each chromosome omission.
omission_comparisons <- function(wide, keys) {
    stopifnot(!anyDuplicated(wide, by = c(keys,"omit")))
    main <- wide[omit == "none"]
    setorderv(main, keys)
    groups <- main[, ..keys]
    values <- as.matrix(main[, ..review_samples])
    omitted <- lapply(autosomes, function(ch) {
        subset <- wide[omit == ch][groups, on = keys]
        stopifnot(nrow(subset) == nrow(groups))
        library_means(as.matrix(subset[, ..review_samples]))
    })
    effects <- details <- list()
    for (name in rownames(review_changes)) {
        estimates <- library_comparison(values, name)
        leave <- vapply(omitted, function(means) drop(means %*% review_changes[name, ]), numeric(nrow(groups)))
        colnames(leave) <- autosomes
        effects[[name]] <- cbind(groups, estimates, leave_chr_min = apply(leave,1L,min),
                                 leave_chr_max = apply(leave,1L,max))
        details[[name]] <- cbind(groups, comparison = name, as.data.table(leave))
    }
    list(effects = rbindlist(effects), omissions = rbindlist(details))
}
