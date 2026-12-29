# 36_architecture/molecular_profiles.R
# Each assay has a different number of biological libraries. Omit a
# missing age entirely and leave all other groups in control-first order.
molecular_profiles <- function(regions, out = "36_architecture/tables", digits = 11L) {
    data <- readRDS(file.path(out, "omics.rds"))
    metadata <- data$metadata
    values <- after_export(data$values, digits)
    rows <- match(regions$idx, values$idx)
    stopifnot(!anyNA(rows), !anyDuplicated(values$idx))
    marks <- sort(unique(metadata$mark), method = "radix")
    groups <- c("P12_ctrl","P12_mut","adult_ctrl","adult_mut")
    profiles <- lapply(marks, function(key) {
        tracks <- metadata[mark == key, .(track, group = paste(stage, condition, sep = "_"))]
        present <- groups[groups %in% tracks$group]
        stopifnot(identical(present, groups) || identical(present, groups[3:4]))
        setNames(lapply(present, function(label) {
            ids <- tracks[group == label, track]
            as.matrix(values[rows, ..ids])
        }), present)
    })
    setNames(profiles, marks)
}

# Fit an assay in independent libraries after removing the same adjustment
# from predictor and outcome. Contrasts use actual replicate counts. The
# chromosome distribution conditions on the fitted adjustment.
assay_projection <- function(x, groups, chrom, control = NULL) {
    y <- do.call(cbind, groups)
    n <- vapply(groups, ncol, 1L)
    labels <- rep(seq_along(n), n)
    xr <- adjust_profile(x, control)
    yr <- adjust_profile(y, control)
    slopes <- projection_slope(xr, yr)
    samples <- split(slopes, labels)
    means <- group_means(lapply(seq_along(n), function(i) yr[, labels == i, drop = FALSE]))
    contrasts <- assay_contrasts(groups)
    delta <- means %*% t(contrasts)
    result <- cbind(library_intervals(samples, contrasts), regional_slopes(chrom, xr, delta))
    result[, `:=`(bins = length(x), rho = drop(cor(xr, delta, method = "spearman")),
                  r = drop(cor(xr, delta)))]
    list(results = result, slopes = samples, x = xr, y = yr, effects = delta)
}
