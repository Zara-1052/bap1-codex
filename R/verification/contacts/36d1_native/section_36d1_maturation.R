# 36_architecture/section_36d1_maturation.R
# Does the normal granule trajectory predict the genotype shift at both ages?
# Unit  a regional coordinate in a fit, then a slope from one lab library
# Inputs  36a2 depth and 36c1–2 independent profiles on the same windows
# Outputs  36_architecture/tables/{maturation.rds,projections.tsv,
#          library_projections.tsv,axis_correlations.tsv,measurement_agreement.tsv,depth_effects.tsv}
# Working directory  research/R. Rscript 36_architecture/section_36d1_maturation.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/reference_changes.R")
source("36_architecture/contrast_statistics.R")
setDTthreads(1L)
out <- "36_architecture/tables"
data <- architecture_data(out)
regions <- data$regions
measurements <- data$lab
axes <- normal_changes(regions)
adjustments <- profile_covariates(regions)

# 36d1.1  Distinguish a starting offset from a slower age change ----------
# The slope of one P13 control PC1 profile on the reference change is
# reported per equivalent partner CpG per million. Multiply by the SD
# to express the contrast for a one-SD difference between regions.
x <- regions$raw_B56 - regions$raw_B14
pc1 <- measurements$pc
one_control <- lm(pc1[, 1] ~ x)
main <- hic_projection(x, pc1, regions$chrom, spatial = TRUE)
stopifnot(abs(coef(one_control)[2] - main$slopes[1]) < 1e-12)
print(main$contrasts[, .(contrast, n, pearson, effect_per_sd, lower = lo * x_sd,
                          upper = hi * x_sd, perm)])
print(four_groups)

# 36d1.2  Refit across contact definitions and conditioning sets ----------
# Adjusting both sides for the midpoint avoids choosing one reference age
# as the baseline. Further adjustment uses departures of four non-granule
# groups. These projections address shared variation without identifying
# a unique cellular mixture.
compare_score <- function(name, matrix, predictor, values, scale, setting, spatial) {
    fit <- hic_projection(values, matrix, regions$chrom, adjustments[[setting]], spatial)
    keys <- data.table(score = name, predictor = predictor, mode = scale, covariates = setting)
    interval <- cbind(fit$contrasts, keys)
    samples <- cbind(keys, as.data.table(as.list(setNames(fit$slopes, data$libraries))))
    list(interval = interval, samples = samples)
}
comparisons <- list()
standard <- normal_changes(regions, "z")
rank_change <- standardize_mb(rank(regions$raw_B56)) - standardize_mb(rank(regions$raw_B14))
additional <- c("pc","transAB","raw_color","raw_all","balanced_all","balanced_trans",
                "balanced_ultra","balanced_near")
for (name in names(measurements)) {
    y <- measurements[[name]]
    cat("Projection of", name, "in", ncol(y), "libraries\n")
    for (setting in names(adjustments)) {
        comparisons[[length(comparisons)+1L]] <- compare_score(name, y, "mature", axes$mature, "raw",
                                             setting, setting %in% c("none","comp","base"))
    }
    if (!name %in% additional) next
    for (predictor in setdiff(names(axes), "mature")) {
        comparisons[[length(comparisons)+1L]] <- compare_score(name, y, predictor, axes[[predictor]], "raw",
                                                              "none", FALSE)
    }
    for (setting in c("none","comp")) {
        comparisons[[length(comparisons)+1L]] <- compare_score(name, standardize_mb(y), "mature",
                                                     standard$mature, "z", setting, TRUE)
        comparisons[[length(comparisons)+1L]] <- compare_score(name, standardize_mb(apply(y, 2L, rank)),
                                                     "mature", rank_change, "rank", setting, FALSE)
    }
}
effects <- rbindlist(lapply(comparisons, "[[", "interval"), use.names = TRUE, fill = TRUE)
slopes <- rbindlist(lapply(comparisons, "[[", "samples"))
axis_correlations <- as.data.table(cor(as.matrix(axes)), keep.rownames = "index")

# 36d1.3  Compare the actual lab measurements, without the predictor ------
# Correlations of genomic shifts and absolute library-wide proportions
# ask different questions. Age and genotype effects can differ between them.
agreement <- list()
for (name in names(measurements)) {
    for (mode in c("raw","z")) {
        transform <- if (mode == "raw") identity else standardize_mb
        delta <- hic_contrasts(transform(measurements[[name]]))
        for (key in colnames(delta)) {
            for (target in c("pc","transAB","raw_color")) {
                other <- hic_contrasts(transform(measurements[[target]]))[, key]
                agreement[[length(agreement)+1L]] <- data.table(score = name, target, contrast = key, mode,
                            r = cor(other, delta[, key]), rho = cor(other, delta[, key], method = "spearman"))
            }
        }
    }
}
agreement <- rbindlist(agreement)
depth <- after_export(fread(file.path(out, "lab_depth.tsv")))
stopifnot(identical(depth$sample, data$libraries))
fractions <- depth[, .(ultra, trans = 1 - cis / all, ultra_all = aut_10mb / all, long_cis = aut_10mb / aut_cis)]
depth_effects <- rbindlist(lapply(names(fractions), function(signal) {
    x <- fractions[[signal]]
    p <- assignment_fractions(x)
    summary <- library_intervals(split(x, rep(1:4, each = 3)))
    summary[, `:=`(signal = signal, perm = unname(p[contrast]))]
    summary
}))
print(depth_effects[signal == "ultra"])
saveRDS(list(regions = regions$idx, axes = axes, adjustment = adjustments, slopes = slopes, effects = effects),
        file.path(out, "maturation.rds"))
write_precise(effects, file.path(out, "projections.tsv"))
write_precise(slopes, file.path(out, "library_projections.tsv"))
write_precise(axis_correlations, file.path(out, "axis_correlations.tsv"))
write_precise(agreement, file.path(out, "measurement_agreement.tsv"))
write_precise(depth_effects, file.path(out, "depth_effects.tsv"))
cat("Saved", nrow(slopes), "regional fits across 12 libraries in", out, "\n")
