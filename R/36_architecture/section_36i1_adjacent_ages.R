# 36_architecture/section_36i1_adjacent_ages.R
# Which part of the normal time course retains an association after adjusting for adjacent ages?
# Unit  one normal change per 1 Mb interval and one slope per laboratory library
# Inputs  36g1 regional features from the atlas and laboratory assays
# Outputs  36_architecture/tables/{epochs.tsv,epoch_design.rds}
# Working directory  research/R. Rscript 36_architecture/section_36i1_adjacent_ages.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
d <- features$regions
models <- list(broad = c("B0","B14","B56","old"), split = c("B0","B14","B21","B56","old"),
               two = c("B0","B14","B56"), hybrid = c("F0","F14","F56"), stage = c("S1","S2","S4","S5"))
assays <- c("pc","transAB","raw_color","u10_near","hmc","mc","fraction","total","RNA_gene")
base <- profile_covariates(d)$base

# 36i1.1  Scale each difference over the whole reference grid -------------
# Adjacent age windows can share a group of cells. A coefficient measures
# the relation to one interval holding the others fixed, conditional on
# this common reference. Standardize before imposing assay-specific masks.
predictors <- lapply(models, function(labels) {
    columns <- paste0("raw_", labels)
    x <- as.matrix(d[, ..columns])
    change <- x[, -1L, drop = FALSE] - x[, -ncol(x), drop = FALSE]
    colnames(change) <- paste(head(labels,-1), tail(labels,-1), sep = "-")
    standardize_mb(change)
})
print(cor(predictors$broad))
print(head(predictors$split))

# 36i1.2  Adjust every library for the remaining age changes ---------------
# The second model adds local sequence, chromosome and the P14/P56
# midpoint. Either model may leave a small residual predictor SD.
results <- list()
for (model in names(predictors)) {
    x <- predictors[[model]]
    for (cov in c("mutual","base")) for (interval in colnames(x)) {
        controls <- x[, colnames(x) != interval, drop = FALSE]
        if (cov == "base") controls <- cbind(controls, base)
        for (target in assays) {
            values <- all_groups(features, target)
            ok <- complete.cases(do.call(cbind, values))
            groups <- lapply(values, function(v) v[ok, , drop = FALSE])
            fit <- assay_projection(x[ok, interval], groups, d$chrom[ok], controls[ok, , drop = FALSE])
            scores <- fit$results[, .(contrast = early_label(contrast), partial_r = r, estimate, se, lo, hi,
                                   df, rep_min, rep_max, chr_lo, chr_hi, leave_chr_min, leave_chr_max)]
            results[[length(results) + 1L]] <- cbind(model = model, cov = cov, interval = interval,
                                     target = target, x_sd = population_sd(fit$x), scores)
        }
    }
}
summary <- rbindlist(results)
print(summary[model %in% c("two","hybrid") & target == "pc" & contrast == "interaction",
              .(model, cov, interval, estimate, lo, hi, partial_r)])
saveRDS(list(idx = d$idx, predictors = predictors, baseline = base), file.path(out, "epoch_design.rds"))
write_precise(summary, file.path(out, "epochs.tsv"))
cat("Saved", nrow(summary), "mutual age adjustments in", out, "\n")
