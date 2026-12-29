# 37_nuclear/section_37n_activity.R
# Does normal P14 signal strength distinguish opposite mutant responses?
# Unit  a site within a timing tail and its weighted contribution to a library
# Inputs  37m1 timing bins, 41 and 42 lab measurements, 20a sample labels
# Outputs  37_nuclear/tables/strength_{effects,libraries}.tsv.gz and strength_weights.rds
# Working directory  research/R. Rscript 37_nuclear/section_37n_activity.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/regulatory_sites.R")
source("37_nuclear/timing_comparisons.R")
source("37_nuclear/weighted_sites.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
tracks <- nuclear_tracks()
pools <- dna_pools()
effects <- concentrations <- membership <- list()

# 37n.1  Compare strong with weak P14 sites within each timing tail ---------
# These are subsets of the existing timing groups. For the Frank centers
# also test the earlier P7/P60 binary peak calls before and after weighting.
activity_weights <- function(d, label) {
    high <- d$time_group %in% 1L
    low <- d$time_group %in% -1L
    weights <- list(timing_all = two_tail_weights(high, low))
    bins <- c(setNames(as.list(0:9), paste0("bin", 1:10)), list(weak = 0:2, medium = 3:6, strong = 7:9))
    for (id in names(bins)) {
        belongs <- d$mid_bin %in% bins[[id]]
        weights[[id]] <- two_tail_weights(high & belongs, low & belongs)
    }
    if (label == "frank") {
        late <- d$ac_frank == "Late"
        early <- d$ac_frank == "Early"
        active <- d$d8 >= .15
        weights$broad_all <- two_tail_weights(late, early)
        weights$broad_match_d8 <- stratified_overlap(d$d8, late, late | early, 30L)
        weights$broad_match_timing <- stratified_overlap(d$timing, late, late | early, 30L)
        weights$broad_active <- two_tail_weights(late & active, early & active)
        weights$broad_active_match_d8 <- stratified_overlap(d$d8, late, (late | early) & active, 30L)
        weights$broad_d8_low <- two_tail_weights(late & !active, early & !active)
        weights$timing_match_broad_class <- stratified_overlap(d$ac_frank, high, high | low, 1L)
        for (category in c("Both", "Early", "Late", "Neither", "Uncertain")) {
            within <- d$ac_frank == category
            if (min(sum(high & within), sum(low & within)) > 10L) {
                weights[[paste0("timing_within_", category)]] <- two_tail_weights(high & within, low & within)
            }
        }
    }
    weights
}

# 37n.2  Fraction of weighted H3K27ac supplied by the largest tenth ---------
# Both the cutoff and total use the measured, positive-weight subset.
strongest_tenth <- function(weight, signal) {
    use <- which(weight > 0)
    contribution <- weight[use] * signal[use]
    n <- ceiling(length(use) * .10)
    sum(head(sort(contribution, decreasing = TRUE), n)) / sum(contribution)
}
for (label in c("lineage", "frank")) {
    panel <- fixed_timing(label, out, tracks)
    d <- panel$sites
    ranks <- site_percentiles(panel$signal)
    weights <- activity_weights(d, label)
    summaries <- list()
    for (id in names(weights)) {
        a <- weights[[id]]$high
        b <- weights[[id]]$low
        stopifnot(max(a * b) == 0, length(a) == nrow(d))
        tag <- data.table(panel = label, subset = id, n1 = sum(a > 0), n0 = sum(b > 0),
                   ess1 = 1 / sum(a^2), ess0 = 1 / sum(b^2), mean_d8_1 = sum(a * d$d8), mean_d8_0 = sum(b * d$d8),
                   mean_d4_1 = sum(a * d$d4), mean_d4_0 = sum(b * d$d4),
                   mean_d14_1 = sum(a * d$d14), mean_d14_0 = sum(b * d$d14), history = sum((a - b) * d$timing))
        keep <- which(a + b > 0)
        membership[[paste(label, id)]] <- data.table(panel = label, subset = id,
                         source_index = d$source_index[keep], high = a[keep], low = b[keep])
        by_group <- list(high = weighted_values(a, panel, ranks), low = weighted_values(b, panel, ranks))
        summaries[[id]] <- cbind(tag, weighted_contrast(by_group, c("high", "low"), tracks, pools))
        ac <- which(tracks$mark == "ac" & tracks$stage %in% c("P12", "adult"))
        amounts <- rbindlist(lapply(ac, function(i) {
            y <- panel$signal[, i]
            data.table(mark = "ac", age = tracks$stage[i], track = tracks$track[i], condition = tracks$condition[i],
                log_ratio = log2(by_group$high$signal[i] / by_group$low$signal[i]),
                geo = by_group$high$log[i] - by_group$low$log[i],
                high = by_group$high$signal[i], low = by_group$low$signal[i],
                top10_high = strongest_tenth(a, y), top10_low = strongest_tenth(b, y))
        }))
        concentrations[[paste(label, id)]] <- cbind(tag, amounts)
    }

    # 37n.3  Apply exactly the same biological replicate design to the three
    # signal scales and all nine DNA readouts. Assess differences between
    # activity strata directly in the next section.
    all_values <- rbindlist(summaries)
    fitted <- library_tests(all_values, tracks, pools, names(tag), by_batch = FALSE)
    print(fitted[mark == "ac" & age == "adult" & method == "ratio", .(panel, subset, n1, n0, delta, lo, hi)])
    effects[[label]] <- fitted
}
write_precise(rbindlist(effects), file.path(out, "strength_effects.tsv.gz"))
write_precise(rbindlist(concentrations), file.path(out, "strength_libraries.tsv.gz"))
saveRDS(rbindlist(membership), file.path(out, "strength_weights.rds"))
cat("Saved all activity contrasts and top-tenth contributions in", out, "\n")
