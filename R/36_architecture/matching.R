# 36_architecture/matching.R
# Match windows with opposing external development on the same chromosome.
# The solver sees only an R-defined matrix of eligible distances. No lab
# outcome or measure of contact between the two windows enters the cost.
match_changes <- function(d, form = "mid", caliper = .5) {
    change <- d$raw_B56 - d$raw_B14
    adjustment <- profile_covariates(d)$base
    residual <- standardize_mb(adjust_profile(change, adjustment))
    quartiles <- quantile(residual, c(.25,.75), names = FALSE)
    lose <- residual <= quartiles[1L] & change < 0
    gain <- residual >= quartiles[2L] & change > 0
    # The sum and midpoint produce identical standardized distances.
    score <- switch(form, mid = d$raw_B14 + d$raw_B56, early = d$raw_B14, late = d$raw_B56)
    neighbor <- d[, .(cpg_local = neighbor_mean(cpg)), by = chrom]
    stopifnot(identical(neighbor$chrom, d$chrom))
    input <- data.table(logCpG = log(d$cpg), localCpG = neighbor$cpg_local, score)
    scaled <- standardize_mb(as.matrix(input))
    optimizer <- reticulate::import("scipy.optimize", convert = FALSE)
    assignments <- alternatives <- list()
    for (ch in paste0("chr", 1:19)) {
        high <- which(gain & d$chrom == ch)
        low <- which(lose & d$chrom == ch)
        if (!length(high) || !length(low)) next
        gaps <- lapply(seq_len(ncol(scaled)), function(i) abs(outer(scaled[high, i], scaled[low, i], "-")))
        euclidean <- sqrt(Reduce(`+`, lapply(gaps, function(x) x^2)))
        max_gap <- Reduce(pmax, gaps)
        possible <- max_gap <= caliper
        # A forbidden pair costs more than any complete feasible solution.
        # Choose the maximum number of pairs, then minimize total distance.
        cost <- euclidean
        cost[!possible] <- 1e6
        solution <- optimizer$linear_sum_assignment(cost)
        row <- as.integer(array_from_file(solution[[0L]])) + 1L
        col <- as.integer(array_from_file(solution[[1L]])) + 1L
        pick <- cbind(row, col)
        chosen <- matrix(FALSE, nrow(cost), ncol(cost))
        chosen[pick] <- possible[pick]
        use <- possible[pick]
        assignments[[ch]] <- data.table(form, chrom = ch, gain = high[row[use]], loss = low[col[use]],
                                       distance = euclidean[pick][use])
        alternatives[[ch]] <- data.table(form, chrom = ch,
               gain_idx = rep(d$idx[high], length(low)), loss_idx = rep(d$idx[low], each = length(high)),
               distance = c(euclidean), max_gap = c(max_gap), eligible = c(possible), selected = c(chosen))
    }
    selected <- rbindlist(assignments)
    stopifnot(!anyDuplicated(selected$gain), !anyDuplicated(selected$loss),
              !length(intersect(selected$gain, selected$loss)))
    selected[, `:=`(gain_idx = d$idx[gain], loss_idx = d$idx[loss],
                   gain_center = d$center[gain], loss_center = d$center[loss])]
    eligible <- cbind(d[, .(idx, chrom, center)], input, change, residual, gain, lose)
    eligible[, assigned := idx %in% c(selected$gain_idx, selected$loss_idx)]
    # Use the SD in the entire coverage-eligible population. Scaling by
    # the dispersion among pairs would change the meaning of the caliper.
    metrics <- cbind(input, d[, .(B14 = raw_B14, B56 = raw_B56, dip_change = raw_B56 - raw_B14,
                hybrid_change = raw_F56 - raw_F14, age_old = raw_old - raw_B56, central_cpg = cpg * 1e6)])
    balance <- rbindlist(lapply(names(metrics), function(metric) {
        all <- metrics[[metric]]
        x <- all[selected$gain]
        w <- all[selected$loss]
        spread <- population_sd(all)
        data.table(form, metric, pairs = length(x), n_gain = sum(gain), n_loss = sum(lose),
               gain = mean(x), loss = mean(w), smd = mean(x - w) / spread, max_abs_z = max(abs(x - w)) / spread)
    }))
    list(pairs = selected, balance = balance, alternatives = rbindlist(alternatives),
         candidates = eligible, quartiles = quartiles, caliper = caliper)
}

# Chromosome bootstrap of pair differences. The same integer weights apply
# to all outcomes in a comparison. Resampling keeps partners together.
pair_resampling <- function(values, chromosome, seed, repeats) {
    weight <- chromosome_draws(chromosome, repeats, seed)
    index <- match(chromosome, colnames(weight))
    sizes <- tabulate(index, ncol(weight))
    grouped <- rowsum(values, index, reorder = TRUE)
    (weight %*% grouped) / as.vector(weight %*% sizes)
}
