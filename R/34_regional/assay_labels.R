# 34_regional/assay_labels.R
# Compare a measured assay against the same four DNA outcomes under each
# balanced subdivision of its libraries. Return the complete distribution,
# a pairwise comparison per observed control-mutant pair and the support.
source("34_regional/age_fields.R")
source("34_regional/block_means.R")
source("34_regional/label_contrasts.R")
assay_exchange <- function(d, signal, assay, mode) {
    n <- ncol(signal) %/% 2L
    outcomes <- c("total","fraction","hmc","mc")
    y <- as.matrix(d[, unname(age_targets[outcomes]), with = FALSE])
    colnames(y) <- outcomes
    stopifnot(nrow(signal) == nrow(y), ncol(signal) == 2L * n,
              all(is.finite(signal)), all(is.finite(y)))
    strata <- NULL
    if (mode == "within") {
        # Pool across all labels before defining joint octiles. Remove
        # the same stratum mean from the two sets of measurements.
        strata <- data.table(early = quantile_bins(d$P13_meanpc,8L),
                             adult = quantile_bins(d$adult_meanpc,8L),
                             signal = quantile_bins(replicate_means(signal),8L))
        x <- cbind(signal,y)
        group <- regional_groups(x, strata)
        centered <- x - group$mean[group$index, ]
        signal <- centered[, seq_len(2L * n), drop = FALSE]
        y <- centered[, 2L * n + seq_len(ncol(y)), drop = FALSE]
    } else if (mode == "rank") {
        signal <- apply(signal, 2L, rank) / nrow(signal)
    } else stopifnot(mode == "raw")
    # Each split has a sign-reversed counterpart. Evaluate the one
    # containing the first control, then count it twice. Process 16 splits
    # together to keep the memory needed for full-row ranks bounded.
    weights <- genotype_contrasts(n, half = TRUE)
    dna <- rank_columns(y)
    rho <- matrix(NA_real_, ncol(weights), length(outcomes), dimnames = list(colnames(weights), outcomes))
    for (first in seq.int(1L,ncol(weights),16L)) {
        take <- first:min(first + 15L,ncol(weights))
        delta <- signed_changes(signal, weights[,take,drop = FALSE])
        rho[take, ] <- crossprod(rank_columns(delta),dna)
    }
    observed <- rho[1,]
    n_ge <- 2L * colSums(sweep(abs(rho),2L,abs(observed) - 1e-8,">="))
    pairs <- pair_changes(signal)
    r <- crossprod(rank_columns(pairs$delta),dna)
    summary <- data.table(assay, mode, n = nrow(d), outcome = outcomes, rho = observed,
            permutations = 2L * ncol(weights), n_abs_ge = n_ge,
            r_min = apply(r,2L,min), r_max = apply(r,2L,max), positive = colSums(r > 0), pairs = nrow(r))
    pairwise <- data.table(assay, mode, outcome = rep(outcomes, each = nrow(r)),
            control = rep(pairs$control,length(outcomes)), mutant = rep(pairs$mutant,length(outcomes)), rho = as.vector(r))
    distribution <- data.table(assay, mode, controls = colnames(weights), as.data.table(rho))
    list(summary = summary, pairs = pairwise, distribution = distribution, strata = strata)
}
