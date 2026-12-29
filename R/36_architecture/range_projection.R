# 36_architecture/range_projection.R
# The first test concerns lab profiles. The later comparison adds the
# matching contact ratio in independently sequenced normal granule cells.
range_projections <- function(data, profiles, form, partners) {
    regions <- data$regions
    changes <- normal_changes(regions)
    covariates <- profile_covariates(regions)
    predictors <- c("mature","early","late","h_age","aged","same_day","neonatal")
    effects <- samples <- list()
    for (metric in names(profiles[[1L]])) {
        y <- vapply(profiles[data$libraries], function(scores) scores[[metric]], numeric(nrow(regions)))
        finite <- rowSums(is.finite(y)) == ncol(y)
        # Additional adjustments and alternative ages were examined for
        # the three prespecified broad summaries only.
        expanded <- metric %in% c("share","u10_trans","u10_near")
        settings <- if (expanded) c("none","base","comp") else "none"
        for (setting in settings) {
            axes <- if (expanded && setting == "none") predictors else "mature"
            adjust <- function(rows) {
                if (setting == "none") NULL else covariates[[setting]][rows, , drop = FALSE]
            }
            for (axis in axes) {
                x <- changes[[axis]]
                fit <- hic_projection(standardize_mb(x[finite]), y[finite, ], regions$chrom[finite],
                                       adjust(finite), spatial = TRUE, subset_rows = TRUE)
                row <- data.table(form, partners, metric, predictor = axis, cov = setting)
                if ("B14" %in% names(profiles)) {
                    for (key in c("B","F")) {
                        w <- profiles[[paste0(key, "56")]][[metric]] - profiles[[paste0(key, "14")]][[metric]]
                        supported <- finite & is.finite(w)
                        x_public <- adjust_profile(standardize_mb(x[supported]), adjust(supported))
                        w_public <- adjust_profile(w[supported], adjust(supported))
                        field <- if (key == "B") "normal_age" else "normal_F"
                        set(row, j = field, value = projection_slope(x_public, w_public))
                    }
                }
                effects[[length(effects) + 1L]] <- cbind(fit$contrasts, row)
                by_library <- as.data.table(as.list(setNames(fit$slopes, data$libraries)))
                samples[[length(samples) + 1L]] <- cbind(row, by_library)
            }
        }
    }
    list(effects = rbindlist(effects), samples = rbindlist(samples))
}
