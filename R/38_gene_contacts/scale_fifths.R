# 38_gene_contacts/scale_fifths.R
# Contrasts between two tails of positions, retaining the identity of each gene.
source("38_gene_contacts/scale_data.R")
source("38_gene_contacts/scale_models.R")

# Take floor(N/5) genes at both extremes. Two interior cutoffs are rounded
# to the nearest integer. Stable ordering preserves ascending IDs at ties.
gene_fifths <- function(bins) {
    ids <- sort(unique(bins$gene))
    index <- match(bins$gene, ids)
    n <- tabulate(index, nbins = length(ids))
    panel <- data.table(gene = ids, cc = bins$cc[match(ids, bins$gene)], bins = n)
    stopifnot(all(panel$cc[index] == bins$cc))
    N <- length(ids)
    cuts <- c(N %/% 5L, round(.4 * N), round(.6 * N), N - N %/% 5L)
    for (key in two_scores) {
        score <- as.vector(by_gene_sum(bins[[key]] * (1 / n[index]), index))
        order <- rank(score, ties.method = "first")
        fifth <- findInterval(order - 1L, cuts) + 1L
        set(panel, j = key, value = score)
        set(panel, j = paste0(key, "_q"), value = fifth)
        stopifnot(sum(fifth == 1L) == N %/% 5L, sum(fifth == 5L) == N %/% 5L)
    }
    list(genes = panel, index = index, n = n)
}

# In the main contrast each selected bin in one tail has equal weight.
# 'per_CG' reweights *bin summaries* by CG count within gene and tail.
# In particular it still averages previously calculated bin share ratios.
local_weights <- function(bins, index, score, mass = "equal") {
    ranked <- rank_positions(bins, score)
    tails <- scale_weights(ranked)$within[, c("high", "low")] * max(index)
    stopifnot(max(abs(by_gene_sum(tails, index) - 1)) < 1e-10)
    if (mass == "per_CG") {
        tails <- tails * bins$n
        tails <- tails / by_gene_sum(tails, index)[index, ]
    }
    cbind(tails, gap = tails[, 1] - tails[, 2])
}

# Preserve each gene, each tail and each library. The order of the 16
# columns is the same as the verified library key from 38a, plus one for R.
per_gene_values <- function(dna, index, weights) {
    result <- list()
    for (mark in names(dna)) {
        values <- dna[[mark]]
        result[[mark]] <- list(high = by_gene_sum(values * weights[, "high"], index),
                               low = by_gene_sum(values * weights[, "low"], index),
                               difference = by_gene_sum(values * weights[, "gap"], index))
    }
    result
}

# A genomic interval retains the original fifth memberships when dropping
# each chromosome. The 19 leave-one-out means have different denominators.
mean_by_omission <- function(x, chromosome) {
    n <- tabulate(chromosome, nbins = 19L)
    stopifnot(all(n > 0L))
    total <- as.vector(by_gene_sum(x, chromosome))
    c(mean(x), (sum(x) - total) / (length(x) - n))
}
