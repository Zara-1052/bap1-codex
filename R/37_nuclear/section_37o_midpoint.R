# 37_nuclear/section_37o_midpoint.R
# Does P14 H3K27ac still separate Bap1 responses at similar P10 and P20 activity?
# Unit  a weighted activity-by-timing group, measured within each lab library
# Inputs  37m1 timing assignments and 41/42 measurements
# Outputs  37_nuclear/tables/midpoint_{support,libraries,effects}.tsv.gz,
#          midpoint_fits.rds, midpoint_weights.rds and lineage_curve_weights.rds
# Working directory  research/R. Rscript 37_nuclear/section_37o_midpoint.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/regulatory_sites.R")
source("37_nuclear/timing_comparisons.R")
source("37_nuclear/weighted_sites.R")
source("37_nuclear/midpoint_overlap.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
tracks <- nuclear_tracks()
pools <- dna_pools()
comparisons <- list(strong = c("strong 1", "strong -1"), weak = c("weak 1", "weak -1"),
                    strong_minus_weak = c("strong 1", "strong -1", "weak -1", "weak 1"),
                    late_strength = c("strong 1", "weak 1"), early_strength = c("strong -1", "weak -1"))
support <- saved <- fits <- estimates <- lib <- list()
for (label in c("lineage", "frank")) {
    panel <- fixed_timing(label, out, tracks)
    d <- panel$sites
    ranks <- site_percentiles(panel$signal)
    # 37o.1  Compare unweighted arms with endpoint-matched alternatives -----
    # Retain every covariate mean, including those absent from the fit.
    extra <- developmental_scores(d, .05)
    setnames(extra, "strength", "log_endpoint_mean")
    extra[, c("nref", "ncg", "overlap_etv", "overlap_enh") := .(d$nref, d$ncg, +d$etv_bound, +d$inside_enh)]
    if (label == "frank") {
        for (category in sort(unique(d$ac_frank))) extra[[paste0("frank_", category)]] <- as.numeric(d$ac_frank == category)
    }
    models <- c("unweighted", "development", "development_Brd4")
    if (label == "frank") models <- c(models, "ac_status")
    designs <- rbind(data.table(adjustment = rep(models, each = 2L), strength = rep(c("tails", "halves"), length(models))),
                     data.table(adjustment = "matched_mid", strength = c("quantile", "all_distal")))
    for (i in seq_len(nrow(designs))) {
        spec <- designs$adjustment[i]
        level <- designs$strength[i]
        key <- paste(label, spec, level)
        chosen <- midpoint_design(d, spec, level)
        fits[[key]] <- chosen$fits
        summary <- list()
        valid <- TRUE
        for (id in names(chosen$arms)) {
            arm <- chosen$arms[[id]]
            w <- arm$w
            stopifnot(abs(sum(w) - 1) < 1e-9, min(w) >= 0)
            ess <- 1 / sum(w^2)
            available <- ess >= 100 && ess / arm$n >= .05 && (is.na(arm$imbalance) || arm$imbalance < .01)
            meta <- data.table(panel = label, adjustment = spec, strength = level,
                     activity = arm$activity, direction = arm$direction, n = arm$n, ess, max_weight = max(w),
                     imbalance = arm$imbalance, supported = available)
            means <- weighted_columns(w, as.matrix(extra))
            support[[paste(key, id)]] <- cbind(meta, as.data.table(as.list(means)))
            index <- which(w > 0)
            saved[[paste(key, id)]] <- cbind(data.table(source_index = d$source_index[index], weight = w[index]), meta)
            if (available) summary[[id]] <- weighted_values(w, panel, ranks)
            valid <- valid && available
        }
        # All four arms must pass. A supported individual arm still enters
        # the diagnostic table when another arm precludes the comparison.
        if (!valid) { cat("Withheld for poor overlap", key, "\n"); next }
        for (comparison in names(comparisons)) {
            values <- weighted_contrast(summary, comparisons[[comparison]], tracks, pools)
            tag <- data.table(panel = label, adjustment = spec, strength = level, comparison)
            lib[[paste(key, comparison)]] <- cbind(tag, values)
        }
    }
}

# 37o.2  Within each library subtract early from late, then weak from strong
# before estimating the genotype difference. For DNA, report B1 and B2
# separately as well as the sex- and batch-adjusted estimate.
libraries <- rbindlist(lib)
keys <- c("panel", "adjustment", "strength", "comparison")
effects <- library_tests(libraries, tracks, pools, keys)
setnames(effects, c("comparison", "B1", "B2"), c("contrast", "b1", "b2"))
setnames(libraries, c("comparison", "contrast"), c("contrast", "value"))
effects[method == "mean", method := "dna"]
libraries[method == "mean", method := "dna"]
print(effects[panel == "lineage" & age == "adult" & contrast == "strong_minus_weak" &
              mark %in% c("ac", "core_sum") & method %in% c("ratio", "dna"),
              .(adjustment, strength, mark, delta, lo, hi)])
weights <- rbindlist(saved)
kept <- weights[panel == "lineage" & supported == TRUE & strength %in% c("tails", "quantile")]
saveRDS(kept, file.path(out, "lineage_curve_weights.rds"))
saveRDS(weights, file.path(out, "midpoint_weights.rds"))
saveRDS(fits, file.path(out, "midpoint_fits.rds"))
write_precise(rbindlist(support, fill = TRUE), file.path(out, "midpoint_support.tsv.gz"))
write_precise(libraries, file.path(out, "midpoint_libraries.tsv.gz"))
write_precise(effects, file.path(out, "midpoint_effects.tsv.gz"))
cat("Saved every support decision and all estimable midpoint contrasts in", out, "\n")
