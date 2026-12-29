# 36_architecture/section_36l6_range_deciles.R
# Where is the difference in regional 5hmCG development largest?
# Unit  one healthy-range decile and a contrast measured in the lab libraries
# Inputs  36e1 site coverage, 36g1 assays and 36l1 contact ratios
# Outputs  36_architecture/tables/{range_plot_values.tsv.gz,range_deciles.tsv,
#          decile_effects.tsv,decile_libraries.tsv,decile_membership.tsv.gz,
#          decile_support.tsv,decile_draws.rds}
# Working directory  research/R. Rscript 36_architecture/section_36l6_range_deciles.R

suppressPackageStartupMessages(library(data.table))
source("36_architecture/regional_features.R")
source("shared/quantile_bins.R")
setDTthreads(1L)
out <- "36_architecture/tables"
features <- readRDS(file.path(out, "regional_features.rds"))
public <- after_export(readRDS(file.path(out, "public_profiles.rds"))$u10_near)
sites <- fread(file.path(out, "site_counts.tsv"))
d <- features$regions
ids <- features$libraries
stopifnot(identical(d$idx, public$idx), identical(d$idx,sites$idx))
x <- public$B56 - public$B14
assays <- list(range = split_hic(as.matrix(public[, ..ids])), hmc = features$molecular$hmc)
points <- d[, .(idx, chrom, center, reference_log_range_change = x)]
assignments <- d[, .(idx, chrom, center)]
deciles <- summaries <- list()

# 36l6.1  Calculate each library mean within its own assay support --------
# The DNA denominator lacks one region that is measured in Hi-C. Compute
# right-closed quantiles separately over observed regions in each assay.
for (assay in names(assays)) {
    groups <- assays[[assay]]
    ok <- complete.cases(do.call(cbind, groups))
    q <- quantile_bins(x[ok], 10L, drop_duplicates = FALSE)
    membership <- rep(NA_integer_, length(ok))
    membership[ok] <- q
    set(assignments, j = assay, value = membership)
    means <- group_means(groups)
    for (contrast in c("controlAge","interaction")) {
        y <- drop(means %*% four_groups[contrast, ])
        set(points, j = paste0(assay, "_", contrast), value = y)
        for (k in 1:10) {
            i <- which(membership == k)
            values <- lapply(groups, function(table) colMeans(table[i, , drop = FALSE]))
            test <- welch_contrast(values, four_groups[contrast, ])
            row <- data.table(assay, contrast, decile = k, n = length(i), x = mean(x[i]))
            deciles[[length(deciles)+1L]] <- cbind(row, test)
            if (contrast == "controlAge") {
                summaries[[length(summaries)+1L]] <- data.table(assay, decile = k,
                         group = rep(0:3, lengths(values)), track = unlist(lapply(groups, colnames)),
                         value = unlist(values, use.names = FALSE))
            }
        }
    }
}
groups <- assays$hmc
y <- group_means(groups)
print(rbindlist(deciles)[assay == "hmc" & decile %in% c(1L,10L)])

# 36l6.2  Refit the low-minus-high comparison after exploratory filters ----
# These exclusions followed inspection of the figure. The large change
# on chromosome 10 motivated a chromosome omission. The other two masks
# increase coverage or remove extreme absolute interactions.
all <- sites$n_common >= 100L
interaction <- drop(y %*% four_groups["interaction", ])
masks <- list(all = all, except_chr10 = all & d$chrom != "chr10",
           high_support = all & sites$n_common >= 5000, trim_extremes = all & abs(interaction) < 3)
results <- support <- resamples <- list()
for (name in names(masks)) {
    ok <- masks[[name]]
    chromosome <- d$chrom[ok]
    decile <- quantile_bins(x[ok], 10L, drop_duplicates = FALSE)
    assignment <- rep(NA_integer_, nrow(d))
    assignment[ok] <- decile
    set(assignments, j = name, value = assignment)
    # The initial 19-column bootstrap failed after excluding chr10.
    # Use the chromosomes present, in matching order, for each sensitivity.
    draws <- chromosome_draws(chromosome, 3500L, 6115L)
    resamples[[name]] <- draws
    support[[name]] <- data.table(sensitivity = name, chromosomes = ncol(draws),
                                  original_19_conformable = ncol(draws) == 19L, regions = sum(ok))
    sample_decile <- function(k) {
        ids <- which(decile == k)
        group <- match(chromosome[ids], colnames(draws))
        summaries <- matrix(0, ncol(draws), ncol(y))
        sums <- rowsum(y[ok, ][ids, ], group)
        summaries[as.integer(rownames(sums)), ] <- sums
        totals <- tabulate(group, ncol(draws))
        (draws %*% summaries) / drop(draws %*% totals)
    }
    sampled <- sample_decile(1L) - sample_decile(10L)
    low <- which(assignment == 1L)
    high <- which(assignment == 10L)
    differences <- lapply(groups, function(m) colMeans(m[low, ]) - colMeans(m[high, ]))
    for (contrast in rownames(four_groups)) {
        coefficients <- four_groups[contrast, ]
        observed <- drop(y %*% coefficients)
        bounds <- quantile(sampled %*% coefficients, c(.025,.975), names = FALSE)
        estimates <- welch_contrast(differences, coefficients)
        row <- data.table(sensitivity = name, contrast = early_label(contrast), bins = sum(ok),
                     n_low = length(low), n_high = length(high), lowest = mean(observed[low]),
                     highest = mean(observed[high]), r = cor(x[ok], observed[ok]),
                     rho = cor(x[ok], observed[ok], method = "spearman"))
        results[[length(results)+1L]] <- cbind(row, estimates, chr_lo = bounds[1L], chr_hi = bounds[2L])
    }
}
summary <- rbindlist(results)
print(summary[contrast == "interaction", .(sensitivity,n_low,n_high,estimate,lo,hi,chr_lo,chr_hi)])
write_precise(summary, file.path(out,"decile_effects.tsv"))
write_precise(points, file.path(out,"range_plot_values.tsv.gz"))
write_precise(rbindlist(deciles), file.path(out,"range_deciles.tsv"))
write_precise(rbindlist(summaries), file.path(out,"decile_libraries.tsv"))
write_precise(assignments, file.path(out,"decile_membership.tsv.gz"))
write_precise(rbindlist(support), file.path(out,"decile_support.tsv"))
saveRDS(resamples, file.path(out,"decile_draws.rds"))
cat("Saved", nrow(summary), "extreme-decile contrasts in", out, "\n")
