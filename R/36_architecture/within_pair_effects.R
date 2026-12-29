# 36_architecture/within_pair_effects.R
# Given a row per mask and measured region, determine pair support and
# estimate all four DNA contrasts on common windows within each mask.
# The input is already in percentage points and retains individual pools.
within_pair_effects <- function(detail, pairs, pools, minimum = 100L) {
    all_regions <- c(pairs$gain_idx, pairs$loss_idx)
    support <- tests <- list()
    for (label in sort(unique(detail$mask), method = "radix")) {
        subset <- detail[mask == label]
        area <- subset[match(all_regions, idx)]
        gain <- seq_len(nrow(pairs))
        loss <- gain + nrow(pairs)
        count <- ifelse(is.na(area$sites), 0L, area$sites)
        both <- pmin(count[gain], count[loss]) >= minimum
        support[[label]] <- cbind(mask = label, pairs[, .(chrom, gain_idx, loss_idx)],
                                 gain_sites = count[gain], loss_sites = count[loss], both)
        cat(label, sum(both), "pairs with", minimum, "or more sites per arm\n")
        if (sum(both) < 10L) next
        methyl <- as.matrix(area[, paste0(pools, "_mc"), with = FALSE])
        hydroxyl <- as.matrix(area[, paste0(pools, "_hmc"), with = FALSE])
        measurements <- list(mc = methyl, hmc = hydroxyl, total = methyl + hydroxyl,
                             share = 100 * hydroxyl / (methyl + hydroxyl))
        groups <- rep(1:4, each = 4)
        average <- function(x) vapply(1:4, function(group) rowMeans(x[, groups == group]), numeric(nrow(x)))
        for (name in names(measurements)) {
            v <- measurements[[name]]
            x <- v[gain[both], ]
            w <- v[loss[both], ]
            delta <- x - w
            means <- average(delta)
            ch <- pairs$chrom[both]
            draw <- pair_resampling(means, ch, 566L, 3000L)
            intervals <- apply(draw %*% t(four_groups), 2L, quantile, c(.025,.975), names = FALSE)
            estimate <- library_intervals(split(colMeans(delta), groups))
            estimate[, contrast := early_label(contrast)]
            tests[[length(tests)+1L]] <- cbind(mask = label, pairs = sum(both), n_chr = uniqueN(ch),
                     sites = sum(count[rep(both, 2)]), measure = name, estimate,
                     gain = drop(four_groups %*% colMeans(average(x))), loss = drop(four_groups %*% colMeans(average(w))),
                     chr_lo = intervals[1L, ], chr_hi = intervals[2L, ], pos = colSums(means %*% t(four_groups) > 0))
        }
    }
    results <- rbindlist(tests)
    list(results = results, support = rbindlist(support))
}
