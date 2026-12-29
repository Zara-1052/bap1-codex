# 34_regional/regional_assays.R
# Common definitions for within-library percentile comparisons on the 25 kb grid.
dna_marks <- c("mc", "hmc", "total", "fraction")
regional_marks <- c("ub", "ac", "me3", "atac", "k36me2", "k36me3", "ring", "z", "zac", "zub", "gst")
column_ranks <- function(x) {
    apply(x, 2L, function(v) {
        rank(v, ties.method = "average", na.last = "keep") / sum(!is.na(v)) * 100
    })
}
# The original mean accumulated one replicate at a time. Retain this order
# so that PC1 and H2AK119ub quintile assignments can be checked at ties.
replicate_means <- function(x) {
    if (anyNA(x)) {
        count <- rowSums(!is.na(x))
        x[is.na(x)] <- 0
        count[count == 0L] <- NA_integer_
    } else count <- ncol(x)
    Reduce("+", as.list(as.data.frame(x))) / count
}

# Independent within-age sample model with separate additive terms for
# sex and batch when they vary in the particular assay.
regional_model <- function(values, samples) {
    design <- data.frame(mut = as.integer(samples$condition == "mut"))
    for (field in c("batch", "sex")) {
        if (length(unique(samples[[field]])) > 1L) design[[field]] <- factor(samples[[field]])
    }
    x <- model.matrix(~ ., data = design)
    stopifnot(qr(x)$rank == ncol(x), nrow(x) > ncol(x), names(design)[1] == "mut")
    fit <- lm.fit(x, values)
    shift <- unname(fit$coefficients[2L])
    df <- fit$df.residual
    se <- sqrt(sum(fit$residuals^2) / df * solve(crossprod(x))[2L, 2L])
    half <- qt(.975, df) * se
    data.table(contrast = shift, se, lo = shift - half, hi = shift + half,
               p = 2 * pt(-abs(shift / se), df), df)
}

# One outcome per biological library. DNA requires at least ten common
# CpGs and finite values in every pool of the current age.
regional_test <- function(d, samples, high, low, label) {
    stopifnot(!any(high & low), all(samples$stage == samples$stage[1]),
              all(samples$mark == samples$mark[1]))
    mark <- samples$mark[1]
    stage <- samples$stage[1]
    dna <- mark %in% dna_marks
    unit <- if (dna) "percentage_points" else "log2_ratio"
    y <- as.matrix(d[, samples$track, with = FALSE])
    usable <- if (dna) d$ncg >= 10L & rowSums(!is.finite(y)) == 0L else rep(TRUE, nrow(d))
    if (dna) y <- y * 100
    a <- colMeans(y[high & usable, , drop = FALSE])
    b <- colMeans(y[low & usable, , drop = FALSE])
    stopifnot(all(a > 0), all(b > 0))
    effect <- if (dna) a - b else log2(a / b)
    model <- regional_model(effect, samples)
    mut <- samples$condition == "mut"
    ctrl <- !mut
    drop_one <- vapply(seq_len(nrow(samples)), function(i) {
        present <- seq_along(effect) != i
        mean(effect[mut & present]) - mean(effect[ctrl & present])
    }, 0)
    summary <- data.table(subset = label, stage, mark, unit, n_case = sum(high & usable), n_other = sum(low & usable),
               n_ctrl = sum(ctrl), n_mut = sum(mut),
               ctrl_case = mean(a[ctrl]), mut_case = mean(a[mut]), ctrl_other = mean(b[ctrl]), mut_other = mean(b[mut]),
               ctrl_diff = mean(effect[ctrl]), mut_diff = mean(effect[mut]), model,
               min_leave1 = min(drop_one), max_leave1 = max(drop_one),
               separated = min(effect[mut]) > max(effect[ctrl]) | max(effect[mut]) < min(effect[ctrl]))
    by_library <- data.table(subset = label, stage, mark, unit, samples[, .(track, condition, batch, sex)],
                             case_mean = a, other_mean = b, difference = effect)
    list(summary = summary, libraries = by_library)
}
