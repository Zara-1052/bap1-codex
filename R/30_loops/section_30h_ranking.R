# 30_loops/section_30h_ranking.R
# Did the earlier choice of resolution preferentially preserve strong effects?
# Unit  one component with a complete set of distinct resolutions
# Inputs  30e all-candidate tests and the historical winners
# Outputs  tables/ranking_{eligible,strata,diagnostic,draws}.tsv[.gz]
# Working directory  research/R. Rscript 30_loops/section_30h_ranking.R
#
# The genotype labels and test statistics stay fixed. A reassignment moves a
# resolution choice between comparable components. This sensitivity analysis
# cannot determine which individual gains or losses are false discoveries.
suppressPackageStartupMessages(library(data.table))
source("shared/formats.R")
setDTthreads(1L)
output <- "30_loops/tables"
seed <- 8323L
draws <- 10000L
measures <- c("n_hit", "mean_minus_log10_p", "mean_abs_logFC")
# Use the same random number implementation to replay actual assignments.
# Only the independent permutations below go through NumPy.
np <- reticulate::import("numpy", convert = FALSE)
streams <- np$random$SeedSequence(seed)$spawn(6L)
cat("Permutation engine", reticulate::py_to_r(np$`__version__`), "with seed", seed, "\n")

# 30h.1  Identify comparable alternatives without ranking on new P values ----
comparable <- function(tp) {
    fits <- fread(file.path(output, paste0(tp, "_refits.tsv.gz")))
    all_rows <- fits[rule == "all"]
    retained <- fits[rule == "historical", cluster]
    all_rows[, complete := .N > 1L & .N == n[1] & uniqueN(resolution) == .N, by = cluster]
    removed <- all_rows[complete & !cluster %in% retained, unique(cluster)]
    cat(tp, "complete components absent from original test set:", removed, "\n")
    d <- all_rows[complete & cluster %in% retained]
    setorder(d, cluster, resolution)
    stopifnot(all(d[, sum(historical) == 1L & sum(finest) == 1L & uniqueN(chr1) == 1L, by = cluster]$V1),
              all(d$PValue > 0))
    d[, shape := paste(resolution / 1000, collapse = ","), by = cluster]
    d[, span_bin := floor(log2((start2[finest] - start1[finest]) / 50000)), by = cluster]
    d[, n_hit := as.integer(FDR < .05)]
    d[, mean_minus_log10_p := -log10(PValue)]
    d[, mean_abs_logFC := abs(logFC)]
    d
}
adult <- comparable("adult")
early <- comparable("P13")
print(adult[cluster == adult$cluster[1], .(cluster, resolution, historical, shape, span_bin,
                                          n_hit, mean_minus_log10_p, mean_abs_logFC)])
fwrite(rbind(adult, early)[, .(age, cluster, shape, chr1, span_bin, resolution, historical,
                                 n_hit, mean_minus_log10_p, mean_abs_logFC)],
       file.path(output, "ranking_eligible.tsv.gz"), sep = "\t")

# 30h.2  Reassign only the resolution labels within a stratum ----------------
# Rows within each component are ordered from fine to coarse. The expectation
# multiplies every score at one resolution by its fraction of previous wins.
# Permute the old labels in blocks of draws to keep peak memory bounded.
reassign <- function(d, random) {
    setorder(d, cluster, resolution)
    n <- uniqueN(d$cluster)
    width <- uniqueN(d$resolution)
    stopifnot(n * width == nrow(d))
    choices <- which(d$historical) - (seq_len(n) - 1L) * width
    frequencies <- tabulate(choices, nbins = width)
    values <- as.matrix(d[, ..measures])
    observed <- colSums(values[d$historical, , drop = FALSE])
    expected <- colSums(values * (frequencies / n))
    varied <- sum(frequencies > 0) > 1L
    simulated <- matrix(observed, draws, length(measures), byrow = TRUE)
    if (varied) {
        # One row per permutation. The engine consumes a row at a time.
        block <- max(1L, min(draws, as.integer(2e6 / n)))
        for (start in seq(1L, draws, by = block)) {
            ix <- start:min(start + block - 1L, draws)
            labels <- matrix(as.integer(choices), length(ix), n, byrow = TRUE)
            shuffle <- reticulate::py_to_r(random$permuted(labels, axis = 1L))
            stopifnot(identical(tabulate(shuffle[1, ], nbins = width), frequencies))
            picked <- sweep(shuffle, 2, (seq_len(n) - 1L) * width, "+")
            for (j in seq_along(measures)) {
                simulated[ix, j] <- rowSums(matrix(values[picked, j], nrow = length(ix)))
            }
        }
    }
    list(simulated = simulated, expected = expected,
         stratum = data.table(n = n, varied, winners = paste(frequencies, collapse = ","),
                              hits = observed[1], expected = expected[1]))
}

# 30h.3  Compare three increasingly restricted shuffles, separately by age ----
groups <- list(shape = "shape", chrom = c("shape", "chr1"), span = c("shape", "chr1", "span_bin"))
strata <- results <- simulations <- list()
stream <- 0L
for (tp in c("adult", "P13")) for (level in names(groups)) {
    d <- copy(if (tp == "adult") adult else early)
    random <- np$random$default_rng(streams[[stream]])
    stream <- stream + 1L
    keys <- groups[[level]]
    setorderv(d, c(keys, "cluster", "resolution"))
    d[, stratum := .GRP, by = keys]
    expected <- numeric(length(measures))
    sims <- matrix(0, draws, length(measures), dimnames = list(NULL, measures))
    summaries <- list()
    for (i in unique(d$stratum)) {
        part <- d[stratum == i]
        one <- reassign(part, random)
        expected <- expected + one$expected
        sims <- sims + one$simulated
        summaries[[i]] <- cbind(data.table(age = tp, match = level), part[1, ..keys], one$stratum)
    }
    table <- rbindlist(summaries)
    n <- uniqueN(d$cluster)
    denominator <- c(1, n, n)
    actual <- colSums(d[historical == TRUE, ..measures]) / denominator
    expected <- expected / denominator
    sims <- sweep(sims, 2L, denominator, "/")
    stopifnot(sum(table$n) == n, sum(table$hits) == actual[1])
    # The expectation is analytic. Check the simulated mean against it.
    mcse <- apply(sims, 2L, sd) / sqrt(draws)
    stopifnot(all(abs(colMeans(sims) - expected) <= 6 * mcse + 1e-9))
    label <- paste(tp, level)
    strata[[label]] <- table
    simulations[[label]] <- data.table(sims, age = tp, match = level)
    results[[label]] <- data.table(age = tp, match = level, measure = measures, n = n,
        n_varied = sum(table$n[table$varied]), strata = nrow(table),
        actual, expected, excess = actual - expected, lo = apply(sims, 2L, quantile, .025),
        hi = apply(sims, 2L, quantile, .975), n_at_least = colSums(sweep(sims, 2, actual - 1e-10, ">=")), draws)
    print(results[[label]])
}
fwrite(rbindlist(strata, fill = TRUE), file.path(output, "ranking_strata.tsv"), sep = "\t")
fwrite(rbindlist(results), file.path(output, "ranking_diagnostic.tsv"), sep = "\t")
fwrite(rbindlist(simulations), file.path(output, "ranking_draws.tsv.gz"), sep = "\t")
cat("Saved all reassignment summaries and every draw to", output, "\n")
