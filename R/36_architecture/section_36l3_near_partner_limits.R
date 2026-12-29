# 36_architecture/section_36l3_near_partner_limits.R
# Does the range association depend on the closest megabase neighbors?
# Unit  one contact ratio per healthy pool, then a fitted lab-library slope
# Inputs  36b4 B and F pools, 36l1 scores and 36g1 measured laboratory phenotypes
# Outputs  36_architecture/tables/{joint_sensitivity.tsv,near_denominators.rds}
# Working directory  research/R. Rscript 36_architecture/section_36l3_near_partner_limits.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("36_architecture/contact_range.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
d <- features$regions
grid <- readRDS(file.path(out,"grid.rds"))
recorded <- after_export(readRDS(file.path(out,"public_profiles.rds"))$u10_near)
sources <- list(B = c("B14","B56"), F = c("F14","F56"))
assays <- c("pc","u10_near","transAB","hmc","mc","total","fraction","RNA_gene","ac","me3","ub")
controls <- profile_covariates(d)

# 36l3.1  Rebuild the denominator from independent matrix indices ----------
# Keep ≥10 Mb cis contacts fixed. Compare denominators beginning at
# offsets one, two or three. Use the same source and partner mask.
same <- outer(d$chrom, d$chrom, "==")
delta <- abs(outer(d$center, d$center, "-")) / 1e6
values <- amounts <- list()
for (label in unlist(sources)) {
    packed <- contact_counts(label)
    map <- unpack_map(packed, nrow(grid))[d$idx + 1L, d$idx + 1L]
    long <- rowSums(map * (same & delta >= 10))
    near <- vapply(1:3, function(minimum) rowSums(map * (same & delta >= minimum & delta < 10)),
                   numeric(nrow(d)))
    stopifnot(all(near > 0), min(long) > 0)
    values[[label]] <- log2(long / near)
    stopifnot(max(abs(values[[label]][,1L] - recorded[[label]])) < 1e-9)
    amounts[[label]] <- cbind(long, near)
}

# 36l3.2  Add average range to the background and refit both predictors --
# In the joint fit residualize both the response and the tested predictor
# against the other axis. The correlation describes the residual signals.
results <- list()
for (source in names(sources)) for (minimum in 1:3) {
    early <- sources[[source]][1L]
    late <- sources[[source]][2L]
    range <- standardize_mb(values[[late]][, minimum] - values[[early]][, minimum])
    x <- standardize_mb(d[[paste0("raw_",late)]] - d[[paste0("raw_",early)]])
    state <- standardize_mb(values[[late]][, minimum] + values[[early]][, minimum])
    models <- list(raw = NULL, state = cbind(controls$base,state,state^2),
                   cell = cbind(controls$comp,state,state^2))
    for (model in names(models)) for (assay in assays) {
        groups <- all_groups(features, assay)
        labels <- rep(1:4, vapply(groups, ncol, 1L))
        response <- do.call(cbind, groups)
        ok <- complete.cases(response)
        Z <- if (model == "raw") NULL else models[[model]][ok, ]
        predictors <- adjust_profile(cbind(CpG = x[ok], range = range[ok]), Z)
        y <- adjust_profile(response[ok, ], Z)
        for (mode in c("marginal","joint")) for (j in 1:2) {
            u <- predictors[, j]
            v <- y
            if (mode == "joint") {
                other <- predictors[, 3-j, drop = FALSE]
                u <- adjust_profile(u, other)
                v <- adjust_profile(v, other)
            }
            samples <- projection_slope(u, v)
            estimate <- library_intervals(split(samples, labels))
            estimate[, contrast := early_label(contrast)]
            means <- group_means(lapply(1:4, function(k) v[, labels == k, drop = FALSE]))
            r <- drop(cor(u, means %*% t(four_groups)))
            results[[length(results) + 1L]] <- cbind(source = source, minimum = minimum, model = model,
              assay = assay, mode = mode, dimension = colnames(predictors)[j], estimate,
              n = length(u), partial_r = r, r_axes = cor(predictors[,1L],predictors[,2L]))
        }
    }
    cat(source, "minimum distance", minimum, "Mb\n")
}
summary <- rbindlist(results)
print(summary[source == "B" & model == "state" & assay == "hmc" & contrast == "interaction" &
              mode == "joint", .(minimum, dimension, partial_r, estimate, lo, hi)])
write_precise(summary, file.path(out, "joint_sensitivity.tsv"))
saveRDS(list(idx = d$idx, counts = amounts, log_ratio = values), file.path(out, "near_denominators.rds"))
cat("Saved", nrow(summary), "distance sensitivities in", out, "\n")
