# 36_architecture/regional_features.R
# Use the same measurements, cohort labels and contrast definitions in
# the correlation, matched-pair and prediction analyses. Later sections
# define the predictors available to each model separately.
source("36_architecture/reference_changes.R")
source("36_architecture/contrast_statistics.R")
source("36_architecture/molecular_profiles.R")

# For small groups, form the binary64 sum in library order. Preserve a
# single value per group regardless of group size. Average genotypes
# after averaging the biological samples within each genotype.
mean_libraries <- function(x) {
    total <- x[, 1L]
    if (ncol(x) > 1L) for (j in 2:ncol(x)) total <- total + x[, j]
    total / ncol(x)
}
assay_changes <- function(groups) {
    means <- vapply(groups, mean_libraries, numeric(nrow(groups[[1L]])))
    comparisons <- assay_contrasts(groups)
    result <- lapply(rownames(comparisons), function(key) drop(means %*% comparisons[key, ]))
    names(result) <- rownames(comparisons)
    last <- ncol(means)
    result$base <- (means[, last - 1L] + means[, last]) / 2
    if (last == 4L) result$P12avg <- (means[, 1L] + means[, 2L]) / 2
    result
}

regional_features <- function(out = "36_architecture/tables", digits = 11L) {
    data <- architecture_data(out, digits)
    regions <- data$regions
    profiles <- molecular_profiles(regions, out, digits)
    ranges <- after_export(readRDS(file.path(out, "range_amounts.rds"))$common, digits)
    stopifnot(identical(ranges$idx, regions$idx))
    for (key in c("u10_near","u10_trans","trans_near","share","u10_local")) {
        ids <- paste(data$libraries, key, sep = "__")
        values <- as.matrix(ranges[, ..ids])
        colnames(values) <- data$libraries
        data$lab[[key]] <- values
    }
    effects <- lapply(profiles, assay_changes)
    for (key in names(data$lab)) {
        y <- data$lab[[key]]
        delta <- hic_contrasts(y)
        values <- as.list(as.data.frame(delta))
        values$base <- mean_libraries(y[, 7:12])
        # The original feature label P12avg denotes the early sample
        # average. Actual sampling for a Hi-C predictor was P13.
        values$P12avg <- mean_libraries(y[, 1:6])
        effects[[key]] <- values
    }
    list(regions = regions, axes = normal_changes(regions), lab = data$lab, molecular = profiles,
         effects = effects, libraries = data$libraries)
}
all_groups <- function(features, key) {
    if (key %in% names(features$lab)) return(split_hic(features$lab[[key]]))
    if (!key %in% names(features$molecular)) stop("Unknown assay ", key)
    features$molecular[[key]]
}

# In a prediction matrix keep one name per input measurement. A two-stage
# design can use both the genotype-pooled mean and mutant minus control
# change without merging the biological samples between modalities.
feature_columns <- function(effects, assays, terms) {
    columns <- list()
    for (assay in assays) for (term in terms) {
        if (!term %in% names(effects[[assay]])) stop(assay, " lacks ", term)
        columns[[paste(assay, term, sep = "_")]] <- effects[[assay]][[term]]
    }
    do.call(cbind, columns)
}
