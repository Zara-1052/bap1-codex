# Batch-adjusted ratios in a balanced set of signal libraries.
# d contains log2ratio, condition, batch and replicate. Return the
# mutant-control contrast, its uncertainty and two allocation counts.
test_library_ratio <- function(d) {
    y <- d$log2ratio
    mutant <- d$condition == "mut"
    design <- cbind(intercept = 1, mutant = as.numeric(mutant))
    if (uniqueN(d$batch) > 1L) design <- cbind(design, model.matrix(~factor(batch),d)[,-1,drop = FALSE])
    fit <- lm.fit(design, y)
    beta <- fit$coefficients["mutant"]
    stopifnot(abs(beta - (mean(y[mutant]) - mean(y[!mutant]))) < 1e-12)
    df <- fit$df.residual
    se <- if (df > 0L) sqrt(sum(fit$residuals^2) / df * solve(crossprod(design))[2,2]) else NA_real_
    half <- if (df > 0L) qt(.975,df) * se else NA_real_

    # Under within-batch label exchange, assign exactly half of each
    # batch to mutant. Also constrain swaps to equal suffixes as a
    # sensitivity without assuming those labels represent matched animals.
    blocks <- split(seq_len(nrow(d)), d$batch)
    stopifnot(all(vapply(blocks, function(i) 2L * sum(mutant[i]) == length(i), TRUE)))
    ways <- lapply(blocks, function(i) combn(i, length(i) / 2))
    assignments <- expand.grid(lapply(ways, function(m) seq_len(ncol(m))))
    scores <- numeric(nrow(assignments))
    for (j in seq_along(ways)) {
        ids <- ways[[j]][, assignments[[j]], drop = FALSE]
        scores <- scores + colSums(matrix(y[ids], nrow = nrow(ids)))
    }
    permuted <- 2 * scores / sum(mutant) - 2 * mean(y)
    pairs <- split(seq_len(nrow(d)), paste(d$batch,d$replicate,sep = "_"))
    changes <- vapply(pairs, function(i) {
        stopifnot(length(i) == 2L, sum(mutant[i]) == 1L)
        y[i[mutant[i]]] - y[i[!mutant[i]]]
    }, 0)
    flips <- as.matrix(expand.grid(rep(list(c(-1,1)), length(changes))))
    swapped <- as.vector(flips %*% changes) / length(changes)
    data.table(n_ctrl = sum(!mutant), n_mut = sum(mutant), df, diff_log2ratio = beta, se,
          ci95_low = beta - half, ci95_high = beta + half, ctrl_min = min(y[!mutant]), ctrl_max = max(y[!mutant]),
          mut_min = min(y[mutant]), mut_max = max(y[mutant]),
          two_sided_batch_permutation = mean(abs(permuted) >= abs(beta) - 1e-10), n_batch_perm = length(permuted),
          two_sided_pair_swap = mean(abs(swapped) >= abs(beta) - 1e-10), n_pair_perm = length(swapped))
}
