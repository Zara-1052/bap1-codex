# 30_loops/section_30j_acetylation.R
# Does H3K27ac track the strength of contacts when shared anchors count once?
# Unit  an adult H3K27ac-positive arm occurrence, physical anchor, or loop
# Inputs  30i tested loops by rule and 31a H3K27ac Output workbook
# Outputs  tables/ac_{assignments,correlations,peak_choices,anchor_means}.tsv[.gz],
#          figures/ac_change.pdf
# Working directory  research/R. Rscript 30_loops/section_30j_acetylation.R
source("31_panels/panel_intervals.R")
library(ggplot2)
folder <- "30_loops/tables"
loops <- fread(file.path(folder, "membership.tsv.gz"))
peaks <- readRDS("31_panels/tables/paper_peaks.rds")$adult$K27ac
stopifnot(all(peaks$end - peaks$start + 1L == 401))
cat("Peaks with agreement between Fold and mutant-control concentration sign:",
    sum(sign(peaks$Fold) == sign(peaks$Conc_mut - peaks$Conc_ctrl)), "/", nrow(peaks), "\n")

# 30j.1  Keep both occurrences if both ends have a control H3K27ac flag ------
first <- loops[anchor1_ac == TRUE, .(rule, loop_id, cluster, chrom = chr1, start = start1, end = end1,
                                      logFC, direction, anchor = 1L)]
second <- loops[anchor2_ac == TRUE, .(rule, loop_id, cluster, chrom = chr2, start = start2, end = end2,
                                       logFC, direction, anchor = 2L)]
occurrences <- rbind(first, second)
arms <- unique(occurrences[, ..bed_key])
cat("Arm occurrences across all rules", nrow(occurrences), "distinct coordinates", nrow(arms), "\n")

# 30j.2  Which peak overlaps this coordinate? --------------------------------
# If several peaks touch an arm choose the smallest FDR, then the earliest
# workbook row. Keep the candidate count and unmatched arms. The old plot
# treated the inclusive annotation start as a BED start.
best_peak <- function(ranges) {
    pairs <- findOverlaps(as_ranges(arms), as_ranges(ranges))
    matches <- data.table(arm = queryHits(pairs), row = subjectHits(pairs))
    matches[, `:=`(FDR = peaks$FDR[row], Fold = peaks$Fold[row], source = peaks$source_row[row])]
    setorder(matches, arm, FDR, source)
    best <- matches[, .(n = .N, winner = source[1], change = Fold[1]), by = arm]
    cbind(arms, best[match(seq_len(nrow(arms)), best$arm), .(n, winner, change)])
}
summits <- peak_regions(peaks, "summit")
legacy <- copy(summits)
legacy[, start := start + 1L]
choices <- list(as_staged = best_peak(legacy), summit_bed = best_peak(summits),
                full_bed = best_peak(peak_regions(peaks, "full")),
                live = best_peak(peak_regions(peaks, "archive_full")))
for (name in names(choices)) {
    d <- choices[[name]]
    d[is.na(n), n := 0L]
    index <- d[occurrences, on = bed_key, which = TRUE]
    stopifnot(length(index) == nrow(occurrences), !anyNA(index))
    occurrences[, (name) := d$change[index]]
    cat(name, "unassigned", sum(d$n == 0L), "several candidates", sum(d$n > 1L), "\n")
}
print(occurrences[rule == "historical" & is.na(as_staged) & !is.na(full_bed)][1])

# 30j.3  Change the denominator and leave out one chromosome at a time --------
# A mean for one coordinate gives a shared anchor the same weight as a
# singleton. A mean for one loop instead averages its eligible acetylated arms.
results <- list()
for (method in unique(occurrences$rule)) {
    for (version in names(choices)) {
        d <- occurrences[rule == method & !is.na(get(version)),
                         .(chrom, start, end, loop_id, logFC, ac = get(version))]
        # One peak per coordinate. The old pandas mean of identical
        # copies first formed their total, then divided. R's mean can
        # round differently and split tied ranks. Retain a direct, single
        # copy too, so we can measure this numerical effect separately.
        anchor <- d[, .(logFC = mean(logFC), ac = (ac[1] * .N) / .N,
                        one_copy = ac[1], n = .N), by = bed_key]
        loop <- d[, .(logFC = mean(logFC), ac = mean(ac)), by = .(chrom, loop_id)]
        if (method == "finest" && version == "full_bed") anchor_means <- copy(anchor)
        stable <- copy(anchor)
        stable[, ac := one_copy]
        units <- list(occurrence = d, anchor = anchor, loop = loop, anchor_single_copy = stable)
        for (unit in names(units)) {
            u <- units[[unit]]
            rho <- cor(u$ac, u$logFC, method = "spearman")
            drop <- vapply(autosomes, function(chr) {
                keep <- u$chrom != chr
                cor(u$ac[keep], u$logFC[keep], method = "spearman")
            }, numeric(1))
            results[[paste(method, version, unit)]] <- data.table(rule = method, peak_rule = version, unit,
                n = nrow(u), rho, drop_chrom_min = min(drop), drop_chrom_max = max(drop))
        }
    }
}
correlations <- rbindlist(results)
print(correlations[rule %in% c("historical", "finest")])
fwrite(rbindlist(choices, idcol = "peak_rule"), file.path(folder, "ac_peak_choices.tsv.gz"), sep = "\t")
fwrite(occurrences, file.path(folder, "ac_assignments.tsv.gz"), sep = "\t")
fwrite(correlations, file.path(folder, "ac_correlations.tsv"), sep = "\t")
fwrite(anchor_means, file.path(folder, "ac_anchor_means.tsv.gz"), sep = "\t")
one <- correlations[rule == "finest" & unit == "anchor_single_copy" & peak_rule == "full_bed"]
p <- ggplot(anchor_means, aes(one_copy, logFC)) +
    geom_hline(yintercept = 0, colour = "grey70") +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(colour = "#286681", alpha = .15, size = .8) +
    labs(title = "Adult loop change at acetylated anchors",
         subtitle = sprintf("Finest position, full peaks, %s distinct anchors. Spearman rho = %.3f",
                            format(one$n, big.mark = ","), one$rho),
         x = "H3K27ac log2 fold change (mutant / control)",
         y = "Mean contact log2 fold change (mutant / control)") +
    theme_classic(base_size = 11)
ggsave("30_loops/figures/ac_change.pdf", p, width = 6.7, height = 5)
cat("Saved assignments, correlations and plotted anchor means to", folder, "\n")
