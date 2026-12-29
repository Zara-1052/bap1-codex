# 36_architecture/section_36k3_shared_perturbation.R
# Do two independent perturbations affect the same genomic windows?
# Unit  a contact contrast per megabase, with a slope in each library
# Inputs  36g1 Bap1 contact summaries and 36k2 Chd4 profiles
# Outputs  36_architecture/tables/{cross_perturbation.tsv,chd4_changes.rds}
# Working directory  research/R. Rscript 36_architecture/section_36k3_shared_perturbation.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
data <- readRDS(file.path(out, "chd4_profiles.rds"))
d <- features$regions
ids <- data$subsets$all
stopifnot(identical(data$idx, d$idx))

# 36k3.1  Keep the same separation units in both studies -------------------
# Express the ratios on a log₂ scale, distinguishing long cis / near
# cis from long cis / trans. All partners use the common 1 Mb support.
profiles <- lapply(data$scores[ids], function(v) {
    list(raw_all = v$all, u10_near = v$log_cis, u10_trans = log2(v$w_ultra / v$w_trans),
         trans_near = log2(v$w_trans / v$w_near), raw_near = v$near, raw_ultra = v$ultra, raw_trans = v$trans)
})
keys <- names(profiles[[1L]])
chd4 <- setNames(lapply(keys, function(name) {
    vapply(profiles, function(x) x[[name]], numeric(nrow(d)))
}), keys)
u <- chd4$u10_near
delta <- rowMeans(u[, 4:6]) - rowMeans(u[, 1:3])
print(cor(delta, hic_contrasts(features$lab$u10_near)))

# 36k3.2  Keep chromosome uncertainty separate from library variation -----
# Each resampled chromosome contributes all its windows, including both
# perturbations. Recompute centering and both scale factors on each draw.
draws <- chromosome_draws(d$chrom, 4000L, 1984L)
chromosome <- match(d$chrom, colnames(draws))
resampled_r <- function(x, y) {
    sums <- rowsum(cbind(1, x, y, x^2, y^2, x*y), chromosome, reorder = TRUE)
    a <- draws %*% sums
    numerator <- a[,6] - a[,2] * a[,3] / a[,1]
    denominator <- sqrt((a[,4] - a[,2]^2 / a[,1]) * (a[,5] - a[,3]^2 / a[,1]))
    quantile(numerator / denominator, c(.025,.975), names = FALSE)
}

# 36k3.3  Project in both directions with and without normal covariates ----
# Each interval treats the other study's genomic contrast as fixed.
# These intervals are conditional summaries of distinct mouse cohorts.
design <- profile_covariates(d)
time <- standardize_mb(as.matrix(features$axes[, .(neonatal,early,late,aged)]))
models <- list(none = NULL, temporal = cbind(design$base, time), composition = cbind(design$comp, time))
results <- list()
for (assay in keys) for (model in names(models)) {
    if (model == "none") {
        # The unadjusted comparison retains equal scores when windows
        # share a single partner. Preserve the original column-sum order.
        first <- features$lab[[assay]]
        second <- chd4[[assay]]
        x <- sweep(first, 2L, ordered_means(first), "-")
        y <- sweep(second, 2L, ordered_means(second), "-")
    } else {
        x <- adjust_profile(features$lab[[assay]], models[[model]])
        y <- adjust_profile(chd4[[assay]], models[[model]])
    }
    lab <- hic_contrasts(x)
    for (subset in names(data$subsets)) {
        use <- data$subsets[[subset]]
        selected <- y[, match(use, ids), drop = FALSE]
        ko <- startsWith(use, "ko")
        response <- mean_libraries(selected[, ko]) - mean_libraries(selected[, !ko])
        for (contrast in colnames(lab)) {
            effect <- lab[, contrast]
            ci <- resampled_r(response, effect)
            a <- projection_slope(standardize_mb(effect), selected)
            b <- projection_slope(standardize_mb(response), x)
            external <- welch_contrast(list(a[!ko], a[ko]), c(-1,1))
            internal <- welch_contrast(split(b, rep(1:4, each = 3)), four_groups[contrast, ])
            setnames(external, paste0("Chd4_", names(external)))
            setnames(internal, paste0("Bap1_", names(internal)))
            row <- data.table(assay, cov = model, subset, target = contrast, n = nrow(d),
                 r = cor(response, effect), rho = cor(response, effect, method = "spearman"),
                 chr_lo = ci[1L], chr_hi = ci[2L])
            results[[length(results) + 1L]] <- cbind(row, external, internal)
        }
    }
}
summary <- rbindlist(results)
print(summary[assay == "u10_near" & subset == "all", .(cov, target, r, rho, chr_lo, chr_hi)])
saveRDS(list(idx = d$idx, samples = ids, measurements = chd4, adjustments = models, draws = draws),
        file.path(out, "chd4_changes.rds"))
write_precise(summary, file.path(out, "cross_perturbation.tsv"))
cat("Saved", nrow(summary), "cross-perturbation comparisons in", out, "\n")
