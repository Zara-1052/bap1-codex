# 37_nuclear/partner_effects.R
# Independent library inference for the two lab ages.

# Within one age, three of six libraries take a mutant label. Count the
# two-sided tail among the twenty possible allocations, including ties.
allocation_fraction <- function(x) {
    stopifnot(length(x) == 6L)
    assigned <- combn(6L, 3L)
    difference <- apply(assigned, 2L, function(i) mean(x[i]) - mean(x[-i]))
    observed <- mean(x[4:6]) - mean(x[1:3])
    mean(abs(difference) >= abs(observed) - 1e-9)
}

# Each input matrix contains one row per library, ordered P13 control,
# P13 mutant, adult control, adult mutant. Column 1 uses all chromosomes.
# The other columns omit one autosome from source and partner sets.
age_effects <- function(scores) {
    stopifnot(identical(dim(scores), c(12L, 20L)))
    by_group <- matrix(scores[, 1L], nrow = 3L)
    averages <- rowsum(scores, rep(1:4, each = 3L), reorder = FALSE) / 3
    variances <- apply(by_group, 2L, var) / 3
    tests <- rbind(early = c(-1, 1, 0, 0), adult = c(0, 0, -1, 1),
                   control_dev = c(-1, 0, 1, 0), mutant_dev = c(0, -1, 0, 1),
                   interaction = c(1, -1, -1, 1))
    compared <- tests %*% averages
    beta <- compared[, 1]
    jackknife <- compared[, -1]
    # Welch–Satterthwaite limits on independent library means. Each
    # variance term has two residual degrees of freedom.
    terms <- sweep(tests^2, 2L, variances, "*")
    variance <- rowSums(terms)
    se <- sqrt(variance)
    df <- variance^2 / rowSums(terms^2 / 2)
    margin <- qt(.975, df) * se
    percent <- function(x) 100 * expm1(log(2) * x)
    result <- data.table(test = rownames(tests), log2 = beta, se = se, df = df,
                         lo = beta - margin, hi = beta + margin, fold = 2^beta, percent = percent(beta),
                         percent_lo = percent(beta - margin), percent_hi = percent(beta + margin),
                         nominal = 2 * pt(-abs(beta / se), df),
                         min_jk = apply(jackknife, 1L, min), max_jk = apply(jackknife, 1L, max),
                         n_same_sign = rowSums(sign(jackknife) == sign(beta)))
    # Removing one animal at a time is a separate sensitivity and only
    # applies to two-group comparisons in this analysis.
    extra <- lapply(1:4, function(j) {
        p <- which(tests[j, ] == -1)
        q <- which(tests[j, ] == 1)
        before <- by_group[, p]
        after <- by_group[, q]
        omit <- c(vapply(1:3, function(k) mean(after) - mean(before[-k]), 0),
                  vapply(1:3, function(k) mean(after[-k]) - mean(before), 0))
        data.table(before_geo = 2^mean(before), after_geo = 2^mean(after),
                   worst = min(after) - max(before), best = max(after) - min(before),
                   omit_animal_min = min(omit), omit_animal_max = max(omit),
                   allocation_fraction = if (j <= 2L) allocation_fraction(c(before, after)) else NA_real_)
    })
    cbind(result, rbindlist(extra)[1:5])
}
