# 32_promoters/prediction_error.R
# Shared error measures for chromosome-withheld predictions, including
# the regional extensions in chapters 33–35. One observation per row.
source("shared/formats.R")
prediction_q2 <- function(observed, predicted) {
    1 - sum((observed - predicted)^2) / sum((observed - mean(observed))^2)
}

# Resample chromosomes with replacement while holding predictions fixed.
# This conditions on the fitted models and the original biological samples.
# The denominator always uses the mean of all held-out observations.
chromosome_draws <- function(chrom, n = 3000L, seed = 22119L) {
    labels <- sort(unique(chrom), method = "radix")
    np <- reticulate::import("numpy", convert = FALSE)
    rng <- np$random$default_rng(as.integer(seed))
    weights <- array_from_file(rng$multinomial(as.integer(length(labels)), np$array(rep(1 / length(labels), length(labels))),
                                             size = as.integer(n)))
    stopifnot(all(rowSums(weights) == length(labels)))
    colnames(weights) <- labels
    weights
}
compare_predictions <- function(predictions, comparisons, draws = chromosome_draws(predictions$chrom)) {
    chromosomes <- colnames(draws)
    index <- match(predictions$chrom, chromosomes)
    stopifnot(!anyNA(index), all(tabulate(index, length(chromosomes)) > 0L))
    observed <- predictions$y
    by_chrom <- function(x) as.vector(rowsum(x, index, reorder = TRUE))
    denominator <- by_chrom((observed - mean(observed))^2)
    denominator_draw <- as.vector(draws %*% denominator)
    effects <- per_chr <- list()
    for (i in seq_len(nrow(comparisons))) {
        first <- comparisons$model1[i]
        next_model <- comparisons$model2[i]
        old_error <- (observed - predictions[[first]])^2
        new_error <- (observed - predictions[[next_model]])^2
        saved <- by_chrom(old_error - new_error)
        difference <- sum(saved) / sum(denominator)
        bootstrap <- as.vector(draws %*% saved) / denominator_draw
        bounds <- quantile(bootstrap, c(.025, .975), names = FALSE)
        effects[[i]] <- data.table(model1 = first, model2 = next_model, n = nrow(predictions), delta_q2 = difference,
                       p025 = bounds[1L], p975 = bounds[2L], chrom_better = sum(saved > 0), chrom_total = length(chromosomes))
        per_chr[[i]] <- data.table(model1 = first, model2 = next_model, chrom = chromosomes,
                       n = tabulate(index, length(chromosomes)), sse_saved = saved, sst = denominator,
                       delta_q2 = saved / denominator)
    }
    list(changes = rbindlist(effects), chromosomes = rbindlist(per_chr))
}
