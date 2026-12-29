# 37_nuclear/section_37m1_timing_groups.R
# Which normal sites activate later at a comparable P14 signal?
# Unit  one distal atlas or Frank center with joint DNA coverage
# Inputs  37k3 public profiles, 41f/l and 42b/d/f/g positions and support
# Outputs  37_nuclear/tables/{panel}_timing_groups.rds, _timing_balance.tsv.gz,
#          _timing_indices.rds and _timing_support.rds
# Working directory  research/R. Rscript 37_nuclear/section_37m1_timing_groups.R

suppressPackageStartupMessages({ library(data.table); library(GenomicRanges) })
source("shared/precision.R")
source("37_nuclear/regulatory_sites.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
tracks <- nuclear_tracks()
panels <- c("lineage", "frank")
tests <- data.table(
    score = c("timing", "timing", "Etv1", "Etv1", "Brd4", "Brd4", "timing", "timing", "Etv1", "time1", "time2"),
    stratified_by = c("ctrl8", "ctrl8_strength", "ctrl8", "ctrl8_timing", "ctrl8", "ctrl8_timing",
                      "ctrl8_Etv1", "ctrl8_Brd4", "ctrl8_Brd4", "ctrl8_ctrl14", "ctrl8_ctrl4"))
main <- "ctrl8_0.15"

# 37m1.1  Trace one center through the actual cuts -------------------------
# P14 is day 8 after labeling at P6. The primary timing score compares
# day 14 with day 4, equivalent to nominal P20 and P10.
for (label in panels) {
    panel <- developmental_panel(label, out, tracks)
    sites <- panel$sites
    saveRDS(list(eligible = sites, excluded = panel$excluded), file.path(out, paste0(label, "_timing_support.rds")))
    subsets <- timing_subsets(sites, label)
    active <- sites[subsets[[main]]]
    reference <- developmental_scores(active, .05)
    ranking <- timing_groups(reference, "timing", "ctrl8")
    print(cbind(active[1:3, .(chrom, center, source_index, d4, d8, d14)], ranking[1:3]))
    print(table(ranking$stratum, ranking$group))

    # 37m1.2  Keep each alternative population and conditioning variable
    # visible. The high and low tails are defined from external scores only.
    assignments <- selection <- balance <- list()
    for (regime in names(subsets)) {
        indices <- which(subsets[[regime]])
        cat(label, regime, length(indices), "eligible\n")
        if (length(indices) < 250L) next
        offset <- switch(regime, pc01 = .01, pc1 = .10, .05)
        observed <- sites[indices]
        z <- developmental_scores(observed, offset)
        for (i in seq_len(nrow(tests))) {
            score <- tests$score[i]
            control <- tests$stratified_by[i]
            strata <- strsplit(control, "_", fixed = TRUE)[[1L]]
            grouped <- timing_groups(z, score, strata)
            high <- grouped$group == 1L
            low <- grouped$group == -1L
            stopifnot(min(sum(high), sum(low)) >= 35L, !any(high & low))
            tag <- data.table(panel = label, regime, score, stratified_by = control, n = nrow(grouped),
                              n_high = sum(high), n_low = sum(low), pseudocount = offset)
            id <- paste(regime, score, control, sep = "/")
            # Row positions refer to the eligible table saved above.
            selection[[id]] <- list(tag = tag, indices = indices, stratum = grouped$stratum,
                                    group = grouped$group)
            if (regime == main) {
                assignments[[id]] <- cbind(observed[, .(chrom, center, source_index)],
                    data.table(panel = label, score, stratified_by = control, stratum = grouped$stratum, group = grouped$group))
            }
            checks <- rbindlist(lapply(names(z), function(field) {
                value <- z[[field]]
                a <- mean(value[high])
                b <- mean(value[low])
                data.table(measurement = field, avg_high = a, avg_low = b, diff = a - b,
                           sd = sd(value), rho = cor(z[[score]], value, method = "spearman"))
            }))
            balance[[id]] <- cbind(tag, checks)
        }
    }
    saveRDS(rbindlist(assignments), file.path(out, paste0(label, "_timing_groups.rds")))
    saveRDS(selection, file.path(out, paste0(label, "_timing_indices.rds")))
    write_precise(rbindlist(balance), file.path(out, paste0(label, "_timing_balance.tsv.gz")))
    cat("Saved", length(selection), label, "timing selections in", out, "\n")
}
