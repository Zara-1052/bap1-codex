# 37_nuclear/section_37s2_conditional_history.R
# Do opposing conditional rankings persist after matching other normal measurements?
# Unit  one site with two potential overlap weights, summarized within each library
# Inputs  37r2 conditional groups, 37s1 controls and 41/42 Bap1 measurements
# Outputs  37_nuclear/tables/history_{matched,libraries,balances}.tsv.gz,
#          history_weights.rds and history_models.rds
# Working directory  research/R. Rscript 37_nuclear/section_37s2_conditional_history.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/history_overlap.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
tracks <- subset(nuclear_tracks(), mark %in% history_marks)
pools <- dna_pools()
data <- matched_input(out, tracks)
groups <- readRDS(file.path(out, "normal_lineage_groups.rds"))
rankings <- c(Frank = "Zhao", Zhao = "Frank")
weights <- models <- balance <- libraries <- list()

# 37s2.1  Keep the opposite history and P14 signal similar by design --------
# For each ranking keep its 37r2 conditional extremes. Additional weights
# must balance the observed covariates within that fixed subset.
for (target in names(rankings)) {
    other <- rankings[[target]]
    selection <- groups[reference == target & rule == paste0("given_", other)]
    stopifnot(all(selection$source_index == data$sites$source_index))
    rows <- which(selection$value != 0L)
    high <- selection$value[rows] > 0
    view <- data$sites[rows]
    marker_values <- data$access[rows]
    protein <- data$signal[rows, , drop = FALSE]
    dna <- lapply(data$dna, function(m) m[rows, , drop = FALSE])
    options <- history_terms(target)
    print(view[1:3, .(chrom, center, source_index, Frank, Zhao, mid_bin)])
    for (model in names(options)) {
        fit <- history_weights(view, high, options[[model]])
        a <- fit$a
        b <- fit$b
        id <- paste(target, model)
        tag <- data.table(target, other, model, n_high = sum(high), n_low = sum(!high),
                          ess_high = 1 / sum(a^2), ess_low = 1 / sum(b^2), max_smd = fit$imbalance)
        models[[id]] <- fit[c("coefficients", "iterations", "gradient")]
        weights[[id]] <- data.table(view[, .(chrom, center, source_index)], target, model, w_high = a, w_low = b)
        print(tag)

        # 37s2.2  Report accessibility on the original CPM scale -----------
        # Fit on log2(CPM + 1), then describe weighted mean ratios using
        # untransformed accessibility. Negative-valued scales have no ratio.
        measures <- c(histories, "d4", "d8", "d14", "Frank_P7", "Frank_P60", "nCG", "GC", "distance",
                      "base4", "base14", "raw60", "raw7", names(marker_values))
        balance[[id]] <- rbindlist(lapply(measures, function(name) {
            values <- if (name %in% names(marker_values)) marker_values[[name]] else view[[name]]
            positive <- sum(a * values)
            negative <- sum(b * values)
            delta <- sum((a - b) * values)
            spread <- sqrt(mean((values - mean(values))^2))
            ratio <- if (min(values) >= 0 && min(positive, negative) > 0) log2(positive / negative) else NA_real_
            cbind(tag, data.table(mark = name, average_high = positive, average_low = negative, difference = delta,
                                  log_ratio = ratio, standardized = if (spread > 0) delta / spread else NA_real_))
        }))
        libraries[[id]] <- cbind(history_libraries(a, b, protein, dna, tracks, pools), tag)
    }
}

# 37s2.3  Estimate genotype and age contrasts for every specification ------
values <- rbindlist(libraries)
effects <- library_tests(values, tracks, pools, names(tag), by_batch = FALSE)
setnames(effects, "age", "stage")
unweighted <- fread(file.path(out, "normal_effects.tsv.gz"))[
    panel == "lineage" & ((reference == "Frank" & rule == "given_Zhao") | (reference == "Zhao" & rule == "given_Frank"))]
comparison <- merge(effects[model == "raw"], unweighted, by.x = c("target", "mark", "method", "stage"),
                    by.y = c("reference", "mark", "method", "stage"), all = TRUE)
stopifnot(nrow(comparison) == nrow(unweighted), all(abs(comparison$delta.x - comparison$delta.y) < 2e-8))
print(effects[stage == "adult" & mark %in% c("ac", "core_sum") & method != "average_log",
              .(target, model, mark, delta, lo, hi)])
for (item in c("libraries", "matched", "balances")) {
    table <- switch(item, libraries = values, matched = effects, balances = rbindlist(balance))
    write_precise(table, file.path(out, paste0("history_", item, ".tsv.gz")))
    write_precise(table, file.path(out, paste0("history_", item, "_10g.tsv.gz")), digits = 10L)
}
saveRDS(rbindlist(weights), file.path(out, "history_weights.rds"))
saveRDS(models, file.path(out, "history_models.rds"))
cat("Saved overlap weights, balance, individual measurements and matched estimates in", out, "\n")
