# 36_architecture/section_36i2_age_difference.R
# Does one age interval have a larger association than the next?
# Unit  two slopes measured jointly within the same biological library
# Inputs  36g1 regional features and normal age profiles
# Outputs  36_architecture/tables/{epoch_difference.tsv,epoch_samples.tsv,epoch_splits.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36i2_age_difference.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
d <- features$regions
assays <- c("pc","transAB","raw_color","u10_near","hmc","mc","fraction","total","RNA_gene")
base <- profile_covariates(d)$base
splits <- data.table(source = c("C57","C57_LH","C57_HL","F1","C57_F1","F1_C57","P7","stage"),
    first = c("B0","B0","B0","F0","B0","F0","B7","S1"),
    end_first = c("B14","B14L","B14H","F14","B14","F14","B14","S2"),
    next_start = c("B14","B14H","B14L","F14","F14","B14","B14","S2"),
    last = c("B56","B56","B56","F56","F56","B56","B56","S4"))

# 36i2.1  Refit both slopes together on every chromosome draw -------------
# Collect crossproducts by chromosome, then center within each resample.
# These two-variable normal equations include a fitted intercept. Keep
# the preceding covariate adjustment fixed during the resampling.
resampled_gap <- function(x, y, chrom, draws) {
    index <- match(chrom, colnames(draws))
    n <- tabulate(index, ncol(draws))
    count <- as.vector(draws %*% n)
    total <- function(v) draws %*% rowsum(v, index, reorder = TRUE)
    a <- x[, 1L]
    b <- x[, 2L]
    sa <- drop(total(a))
    sb <- drop(total(b))
    sy <- total(y)
    va <- drop(total(a^2)) - sa^2 / count
    vb <- drop(total(b^2)) - sb^2 / count
    cab <- drop(total(a * b)) - sa * sb / count
    ay <- total(y * a) - (sa / count) * sy
    by <- total(y * b) - (sb / count) * sy
    det <- va * vb - cab^2
    stopifnot(all(det > 0))
    first <- (vb * ay - cab * by) / det
    second <- (va * by - cab * ay) / det
    first - second
}

# 36i2.2  Vary whether the age windows share P14 observations -------------
# The X:A contrasts split the choosing cohort by a proxy for sex.
# The crossed C57/F1 comparisons also change the strain background.
difference <- function(early, late) {
    value <- d[[paste0("raw_", late)]] - d[[paste0("raw_", early)]]
    standardize_mb(value)
}
results <- estimates <- list()
for (i in seq_len(nrow(splits))) {
    setup <- splits[i]
    predictors <- cbind(neonatal = difference(setup$first, setup$end_first),
                        mature = difference(setup$next_start, setup$last))
    for (assay in assays) {
        groups <- all_groups(features, assay)
        values <- do.call(cbind, groups)
        group <- rep(1:4, vapply(groups, ncol, 1L))
        ok <- complete.cases(values)
        chrom <- d$chrom[ok]
        draws <- chromosome_draws(chrom, 4000L, 4299L)
        for (model in c("joint","base")) {
            control <- if (model == "base") base[ok, , drop = FALSE] else NULL
            x <- adjust_profile(predictors[ok, ], control)
            y <- adjust_profile(values[ok, ], control)
            beta <- qr.solve(x, y)
            gap <- beta[1L, ] - beta[2L, ]
            key <- data.table(source = setup$source, assay, model)
            samples <- data.table(sample_column = seq_len(ncol(y)) - 1L, neonatal = beta[1L, ],
                                  mature = beta[2L, ], track = colnames(values))
            estimates[[length(estimates)+1L]] <- cbind(key, samples)
            fit <- library_intervals(split(gap, group))
            fit[, contrast := early_label(contrast)]
            gaps <- resampled_gap(x, y, chrom, draws)
            # Index the first draw directly to check the crossproduct route.
            rows <- rep(seq_along(chrom), draws[1, match(chrom, colnames(draws))])
            direct <- qr.solve(cbind(x[rows, ], 1), y[rows, ])
            stopifnot(max(abs(direct[1, ] - direct[2, ] - gaps[1, ])) < 1e-8)
            group_values <- vapply(1:4, function(k) rowMeans(gaps[, group == k]), numeric(nrow(gaps)))
            ci <- apply(group_values %*% t(four_groups), 2, quantile, c(.025,.975), names = FALSE)
            results[[length(results)+1L]] <- cbind(key, fit, chr_lo = ci[1, ], chr_hi = ci[2, ])
        }
    }
    cat(setup$source, "first interval", setup$first, setup$end_first,
        "second", setup$next_start, setup$last, "\n")
}
summary <- rbindlist(results)
print(summary[assay == "pc" & contrast == "interaction", .(source, model, estimate, lo, hi, chr_lo, chr_hi)])
write_precise(splits, file.path(out, "epoch_splits.tsv"))
write_precise(rbindlist(estimates), file.path(out, "epoch_samples.tsv"))
write_precise(summary, file.path(out, "epoch_difference.tsv"))
cat("Saved", nrow(summary), "tests of two jointly estimated change coefficients in", out, "\n")
