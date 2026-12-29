# 34_regional/label_contrasts.R
# All balanced case-control assignments. Columns index alternative
# labels of complete libraries. The first column keeps observed labels.
source("shared/formats.R")
genotype_contrasts <- function(n, half = FALSE) {
    ctrl <- combn(2L * n, n)
    if (half) ctrl <- ctrl[, ctrl[1L, ] == 1L, drop = FALSE]
    weights <- matrix(1/n, nrow = 2L * n, ncol = ncol(ctrl))
    weights[cbind(as.vector(ctrl), rep(seq_len(ncol(ctrl)), each = n))] <- -1/n
    colnames(weights) <- apply(ctrl - 1L, 2L, paste, collapse = "_")
    stopifnot(max(abs(colSums(weights))) < 1e-12)
    weights
}
# The original used a matrix product of pre-divided signed weights,
# distinct from subtracting two rounded means in 34l1. Use the same
# arithmetic kernel to preserve ties on coarsely measured values.
signed_changes <- function(x, weights) {
    stopifnot(ncol(x) == nrow(weights))
    np <- reticulate::import("numpy", convert = FALSE)
    result <- array_from_file(np$matmul(np$asfortranarray(x), np$asfortranarray(weights)))
    colnames(result) <- colnames(weights)
    result
}
# Rank on the full, identical support. A tie gets its mean rank. The
# normalized columns have zero mean and sum of squares equal to one.
rank_columns <- function(x) {
    stopifnot(all(is.finite(x)))
    ranks <- apply(x, 2L, rank)
    centered <- sweep(ranks, 2L, colMeans(ranks))
    sweep(centered, 2L, sqrt(colSums(centered^2)), "/")
}
# Return all observed mutant-control differences, preserving the order
# of the control index first, and of mutant index within control.
pair_changes <- function(x) {
    n <- ncol(x) %/% 2L
    ctrl <- rep(seq_len(n), each = n)
    mut <- rep(seq_len(n), n)
    list(delta = x[, n + mut] - x[, ctrl], control = ctrl, mutant = mut)
}
trans_metrics <- c("balanced_AoverB", "balanced_activeoverdepleted",
                   "balanced_early_ac","balanced_coding_tss",
                   "raw_early_ac","raw_coding_tss","raw_AoverB","raw_activeoverdepleted")
