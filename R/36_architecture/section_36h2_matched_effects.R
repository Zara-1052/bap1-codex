# 36_architecture/section_36h2_matched_effects.R
# Does the separation between gains and losses develop similarly after Bap1 loss?
# Unit  a gain minus loss difference per region pair and biological library
# Inputs  36g1 regional measurements and 36h1 assignments
# Outputs  36_architecture/tables/{matched.tsv.gz,matched_samples.tsv,
#          matched_effects.tsv,matched.rds,matched_support.tsv.gz}
# Working directory  research/R. Rscript 36_architecture/section_36h2_matched_effects.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("36_architecture/matching.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
selection <- readRDS(file.path(out, "window_matches.rds"))
pairs <- lapply(selection$matches, function(result) copy(result$pairs))
dna <- c("hmc","mc","fraction","total")
assays <- c(dna,"ub","ac","me3","RNA_gene","RNA_sum","pc","transAB","raw_color","u10_near",
            "u10_trans","trans_near","share")
stopifnot(identical(selection$idx, features$regions$idx[selection$rows]))

# 36h2.1  Follow one laboratory control through the 213 main pairs --------
# The two windows need not contact each other. Normal gain minus normal
# loss fixes the direction in every measurement. Give every pair equal mass.
main <- pairs$mid
hmc <- features$molecular$hmc$P12_ctrl[selection$rows, 1L]
one_control <- data.table(gain_idx = main$gain_idx, loss_idx = main$loss_idx,
                    gain = hmc[main$gain], loss = hmc[main$loss])
one_control[, difference := gain - loss]
print(head(one_control))
cat("Mean P12 control 5hmCG difference", mean(one_control$difference), "points\n")

# 36h2.2  Require both arms to be observed in every library ----------------
# Rank within library over all coverage-eligible windows before selecting
# matched pairs. Only positive DNA measures undergo the log sensitivity.
samples <- effects <- support <- list()
for (mode in c("value","rank","log")) for (assay in assays) {
    if (mode == "log" && !assay %in% dna) next
    groups <- all_groups(features, assay)
    sizes <- vapply(groups, ncol, 1L)
    columns <- rep(seq_along(groups), sizes)
    y <- do.call(cbind, groups)[selection$rows, , drop = FALSE]
    if (mode == "rank") {
        y <- apply(y, 2L, function(x) 100 * rank(x, na.last = "keep") / sum(is.finite(x)))
    }
    if (mode == "log") y <- log2(y)
    means <- function(m) vapply(seq_along(groups), function(i) {
        mean_libraries(m[, columns == i, drop = FALSE])
    }, numeric(nrow(m)))
    for (form in names(pairs)) {
        pair <- pairs[[form]]
        both <- complete.cases(y[pair$gain, ]) & complete.cases(y[pair$loss, ])
        gain <- y[pair$gain[both], , drop = FALSE]
        loss <- y[pair$loss[both], , drop = FALSE]
        delta <- gain - loss
        key <- data.table(assay, match = form, mode)
        if (mode == "value") {
            support[[length(support) + 1L]] <- cbind(assay = assay, pair[, .(form, gain_idx, loss_idx)], both)
        }
        if (mode == "value" && assay != "RNA_gene") {
            stopifnot(all(both))
            for (side in c("gain","loss")) {
                arm <- means(if (side == "gain") gain else loss)
                for (j in seq_len(ncol(arm))) set(pair, j = paste(assay, side, j - 1L, sep = "_"), value = arm[, j])
            }
        }
        sample <- data.table(column = seq_len(ncol(delta)) - 1L, gain = colMeans(gain), loss = colMeans(loss),
                             diff = colMeans(gain) - colMeans(loss), track = colnames(y))
        samples[[length(samples) + 1L]] <- cbind(key, sample)

        # 36h2.3  Compare age effects, preserving two sources of variation -
        # Use library slopes for Welch intervals and resample chromosomes
        # with their complete pair sets for geographic variation.
        contrasts <- assay_contrasts(groups)
        values <- means(delta)
        draws <- pair_resampling(values, pair$chrom[both], 3115L, 3000L)
        limits <- apply(draws %*% t(contrasts), 2, quantile, c(.025,.975), names = FALSE)
        estimates <- library_intervals(split(colMeans(delta), columns), contrasts)
        directions <- values %*% t(contrasts)
        details <- data.table(n_pairs = nrow(delta),
                     gain = colMeans(means(gain) %*% t(contrasts)), loss = colMeans(means(loss) %*% t(contrasts)),
                     chr_lo = limits[1L, ], chr_hi = limits[2L, ],
                     positive = colSums(directions > 0), negative = colSums(directions < 0))
        estimates[, contrast := early_label(contrast)]
        effects[[length(effects) + 1L]] <- cbind(estimates, key, details)
    }
}
pair_rows <- rbindlist(pairs)
pair_rows[, c("gain","loss") := NULL]
sample_rows <- rbindlist(samples)
results <- rbindlist(effects)
print(results[match == "mid" & mode == "value" & contrast == "interaction",
              .(assay, n_pairs, estimate, lo, hi, chr_lo, chr_hi, positive, negative)])
saveRDS(list(pairs = pair_rows, samples = sample_rows, effects = results), file.path(out, "matched.rds"))
write_precise(pair_rows, file.path(out, "matched.tsv.gz"))
write_precise(sample_rows, file.path(out, "matched_samples.tsv"))
write_precise(results, file.path(out, "matched_effects.tsv"))
write_precise(rbindlist(support), file.path(out, "matched_support.tsv.gz"))
cat("Saved", nrow(results), "matched contrasts and all contributing libraries in", out, "\n")
