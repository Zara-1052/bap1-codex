# 38_gene_contacts/scale_models.R
# Pool-level and genomic uncertainty answer separate questions. All input
# levels here are in percentage points, except when a score slope is used.

# First 8 rows of the sample key are P12, then adult. In each age there
# are four control pools followed by four mutant pools. Within each group
# the order is two female pools followed by two male pools.
pool_contrasts <- function(level) {
    stopifnot(length(level) == 16L, all(is.finite(level)))
    young <- data.frame(value = level[1:8], male = rep(c(0, 0, 1, 1), 2),
                        mutant = rep(c(0, 1), each = 4))
    design <- model.matrix(~ male + mutant, young)
    fit <- lm.fit(design, young$value)
    effect <- unname(fit$coefficients["mutant"])
    residual_variance <- sum(fit$residuals^2) / fit$df.residual
    v_young <- residual_variance * solve(crossprod(design))[3, 3]
    # Pair only the adult pools that share sex and batch.
    difference <- level[13:16] - level[9:12]
    v_adult <- var(difference) / length(difference)
    # Two independent ages, each with its own sampling variance. The
    # interaction is the adult contrast minus the P12 contrast.
    nu <- (v_young + v_adult)^2 / (v_young^2 / 5 + v_adult^2 / 3)
    stopifnot(abs(effect - (mean(level[5:8]) - mean(level[1:4]))) < 1e-10)
    estimates <- data.table(stage = c("P12", "adult", "interaction"),
        estimate = c(effect, mean(difference), mean(difference) - effect),
        variance = c(v_young, v_adult, v_young + v_adult), df = c(5, 3, nu))
    estimates[, radius := qt(.975, df) * sqrt(variance)]
    estimates
}

# The chromosome interval uses a population SD of the leave-one-out
# estimates, multiplied by sqrt(k-1). Entry 1 is the full estimate.
genomic_interval <- function(x) {
    n <- length(x) - 1L
    stopifnot(n >= 8L, all(is.finite(x)))
    omitted <- x[-1]
    se <- sqrt((n - 1) * mean((omitted - mean(omitted))^2))
    radius <- qt(.975, n - 1L) * se
    c(value = unname(x[1]), lo = unname(x[1] - radius), hi = unname(x[1] + radius))
}

# The identity H = F × S / 100 is applied at each position and pair,
# before taking any tail mean. P12 labels permit all within-sex pairings.
# Averaging the eight comparisons preserves the weight of each P12 pool.
split_hydroxy <- function(dna, pools) {
    terms <- pair_keys <- list()
    for (age in c("P12", "adult")) {
        controls <- which(pools$stage == age & pools$condition == "control")
        mutants <- which(pools$stage == age & pools$condition == "mutant")
        pairs <- CJ(control = controls, mutant = mutants)
        pairs <- pairs[pools$sex[control] == pools$sex[mutant]]
        if (age == "adult") pairs <- pairs[pools$batch[control] == pools$batch[mutant]]
        a <- pairs$control
        b <- pairs$mutant
        stopifnot(length(a) == if (age == "adult") 4L else 8L)
        s <- dna$S
        f <- dna$F / 100
        amount <- (s[, b] - s[, a]) * (f[, b] + f[, a]) / 2
        composition <- (f[, b] - f[, a]) * (s[, b] + s[, a]) / 2
        stopifnot(max(abs(amount + composition - (dna$H[, b] - dna$H[, a]))) < 1e-10)
        terms[[age]] <- cbind(amount = rowMeans(amount), composition = rowMeans(composition))
        pair_keys[[age]] <- data.table(stage = age, control_id = pools$sample_id[a],
            mutant_id = pools$sample_id[b], sex = pools$sex[a], weight = 1 / length(a))
    }
    terms$interaction <- terms$adult - terms$P12
    list(terms = terms, pairs = rbindlist(pair_keys))
}

# Signed weights cancel an intercept. A common nondecreasing map cannot
# enlarge any local gap if each increment is between zero and the original
# gap. Keep positive and negative contributions separately for sharp bounds.
single_bound <- function(x, w) {
    stopifnot(abs(sum(w)) < 1e-9)
    i <- which(w != 0)
    i <- i[order(x[i])]
    above <- -head(cumsum(w[i]), -1L)
    increments <- above * diff(x[i])
    limits <- c(low = sum(pmin(increments, 0)), high = sum(pmax(increments, 0)))
    stopifnot(abs(sum(limits) - sum(x * w)) < 1e-9)
    limits
}
