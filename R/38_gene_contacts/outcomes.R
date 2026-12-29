# 38_gene_contacts/outcomes.R
# Bin-wise DNA outcomes. M, H and T are means over common CpG percentages.
# Calculate H share only after taking these means, pool by pool. A missing
# denominator can still occur in the separate, peak-based comparison.
bin_chemistry <- function(grid, offsets = 8:15, prefix = "") {
    values <- lapply(c("M", "H", "T"), function(mark) {
        ids <- paste0(prefix, mark, offsets)
        x <- as.matrix(grid[, ..ids])
        stopifnot(all(is.finite(x)), min(x) >= 0, max(x) <= 100.0001)
        x
    })
    names(values) <- c("M", "H", "T")
    typed <- values$M + values$H
    values$F <- 100 * values$H / typed
    values$F[typed <= 0] <- NA_real_
    values
}
# Expose both individual adult batch contrasts. Columns are F1,F2,M1,M2
# in controls followed by the same four positions in mutants.
adult_batches <- function(values) {
    difference <- values[, 5:8] - values[, 1:4]
    cbind(batch1 = (difference[, 1] + difference[, 3]) / 2,
          batch2 = (difference[, 2] + difference[, 4]) / 2)
}
# Control DNA by age for prediction models, including squared and cross
# terms to let baseline and scale vary together.
dna_features <- function(grid, prefix, offsets) {
    total <- rowMeans(as.matrix(grid[, paste0("T", offsets), with = FALSE]))
    hydroxy <- rowMeans(as.matrix(grid[, paste0("H", offsets), with = FALSE]))
    x <- data.table(T = total, H = hydroxy, T2 = total^2, H2 = hydroxy^2, TH = total * hydroxy)
    setnames(x, paste0(prefix, "_", names(x)))
    x
}
geometry <- c("log_length", "log_tss", "position", "log_end", "log_n", "strand", "nref_log", "common_ratio")
early <- c("P_T", "P_H", "P_T2", "P_H2", "P_TH")
