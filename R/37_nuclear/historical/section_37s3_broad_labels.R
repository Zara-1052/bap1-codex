# 37_nuclear/historical/section_37s3_broad_labels.R
# What would have changed if the rejected age labels had survived the atlas check?
# Unit  a conditional history effect in a model that uses atlas profiles
# Inputs  37s1 broad and corrected CPM, 37r2 assignments, 37s2 estimates and weights
# Outputs  37_nuclear/historical/broad_{weights.rds,estimates.tsv.gz,summary.tsv}
# Working directory  research/R. Rscript 37_nuclear/historical/section_37s3_broad_labels.R
# Diagnostic only. The first attempt stopped before these models could run.

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/history_overlap.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
history <- "37_nuclear/historical"
tracks <- subset(nuclear_tracks(), mark %in% history_marks)
pools <- dna_pools()
lab <- matched_input(out, tracks)
broad <- readRDS(file.path(history, "broad_labels.rds"))
correct <- fread(file.path(out, "history_matched.tsv.gz"))
current <- readRDS(file.path(out, "history_weights.rds"))
groups <- readRDS(file.path(out, "normal_lineage_groups.rds"))
models <- c("GC_states", "other_cells", "all_measured", "GC_age_only")
rankings <- c(Frank = "Zhao", Zhao = "Frank")
saved <- libraries <- list()

# 37s3.1  Replace only the prior atlas quantities used by these models ------
# The ranked sites are independent of the reference cell classifications.
# Hold the selected pairs and all DNA measurements invariant.
for (target in names(rankings)) {
    assignment <- groups[reference == target & rule == paste0("given_", rankings[[target]])]
    stopifnot(all(assignment$source_index == lab$sites$source_index))
    index <- which(assignment$value != 0L)
    high <- assignment$value[index] > 0
    sites <- lab$sites[index]
    protein <- lab$signal[index, , drop = FALSE]
    dna <- lapply(lab$dna, function(m) m[index, , drop = FALSE])
    for (metric in intersect(names(lab$access), names(broad))) {
        sites[, (metric) := history_log2(1 + broad[[metric]][index])]
    }
    for (model in models) {
        fit <- history_weights(sites, high, history_terms(target)[[model]])
        tag <- data.table(target, model)
        key <- paste(target, model)
        saved[[key]] <- cbind(sites[, .(source_index, chrom, center)], tag, w_high = fit$a, w_low = fit$b)
        libraries[[key]] <- cbind(history_libraries(fit$a, fit$b, protein, dna, tracks, pools), tag)
    }
}

# 37s3.2  Report every difference, including sign and interval decisions ---
alternative <- library_tests(rbindlist(libraries), tracks, pools, c("target", "model"), by_batch = FALSE)
setnames(alternative, "age", "stage")
keys <- c("target", "model", "stage", "method", "mark")
compare <- merge(alternative, correct[model %in% models], by = keys, all = TRUE, suffixes = c("_broad", "_verified"))
stopifnot(!anyNA(compare$delta_verified), !anyNA(compare$delta_broad), nrow(compare) == nrow(alternative))
compare[, shift := delta_verified - delta_broad]
compare[, sign_changed := sign(delta_broad) != sign(delta_verified)]
compare[, interval_changed := (lo_broad > 0 | hi_broad < 0) != (lo_verified > 0 | hi_verified < 0)]
weights <- merge(rbindlist(saved), current[model %in% models], by = c("target", "model", "source_index", "chrom", "center"),
                 all = TRUE, suffixes = c("_broad", "_verified"))
stopifnot(!anyNA(weights))
weight_changes <- weights[, .(max_weight_shift = max(abs(w_high_broad - w_high_verified), abs(w_low_broad - w_low_verified))),
                          by = .(target, model)]
summary <- compare[, .(effects = .N, signs = sum(sign_changed), interval_changes = sum(interval_changed),
            largest_log2_shift = max(abs(shift[method != "mean"])),
            largest_pp_shift = max(abs(shift[method == "mean"]))), by = .(target, model)]
summary <- merge(summary, weight_changes, by = c("target", "model"))
print(summary)
saveRDS(weights, file.path(history, "broad_weights.rds"))
write_precise(compare, file.path(history, "broad_estimates.tsv.gz"))
write_precise(summary, file.path(history, "broad_summary.tsv"))
cat("Saved the hypothetical effects of retaining the rejected atlas labels in", history, "\n")
