# 37_nuclear/atlas_profiles.R
# Quantify each cell state within its age, sex and library. Keep the
# broader historical grouping separately for the failed identity check.

profile_groups <- function(samples, exact_age = TRUE) {
    use <- samples[Dev_stage %in% c("P07", "P14", "P63")]
    stopifnot(all(use[, uniqueN(Lib), by = .(Dev_stage, Sex)]$V1 == 1L))
    if (exact_age) {
        use[, endpoint := fifelse(Dev_stage == "P07", "P4P7", Dev_stage)]
        use[, state := fcase(Cell_type == paste0("GC_mature_", endpoint), "mature",
                             Cell_type == paste0("GC_diff_", endpoint), "diff",
                             Cell_type == "GCP_postnatal", "prog",
                             grepl("^(GC_|GCP_)", Cell_type), "other_age_label", default = "other")]
    } else {
        use[, state := fcase(startsWith(Cell_type, "GC_mature_"), "mature",
                             startsWith(Cell_type, "GC_diff_"), "diff",
                             Cell_type == "GCP_postnatal", "prog", default = "other")]
    }
    use[, exclude := state == "other_age_label" | Cell_type %in% c("Low_quality", "Doublet", "Apoptotic_GCs")]
    use[, profile := paste(Dev_stage, Sex, state, sep = "_")]
    use
}
counts_per_million <- function(grouped, counts, peak_rows) {
    assigned <- grouped[exclude == FALSE]
    results <- records <- list()
    for (key in sort(unique(assigned$profile), method = "radix")) {
        members <- assigned[profile == key]
        signal <- rowSums(counts[, members$key_id, drop = FALSE])
        total <- sum(signal)
        stopifnot(total == sum(members$access_counts))
        results[[key]] <- signal[peak_rows] * 1e6 / total
        records[[key]] <- data.table(profile = key, lib = unique(members$Lib), nuclei = sum(members$n), counts = total,
                                     classes = paste(sort(members$Cell_type, method = "radix"), collapse = ","))
    }
    profiles <- as.data.table(results)
    for (age in c("P07", "P14", "P63")) {
        for (state in c("prog", "diff", "mature", "other")) {
            pair <- paste(age, c("F", "M"), state, sep = "_")
            if (all(pair %in% names(profiles))) {
                profiles[, (paste(age, state, sep = "_")) := (profiles[[pair[1]]] + profiles[[pair[2]]]) / 2]
            }
        }
    }
    list(values = profiles, sources = rbindlist(records))
}
