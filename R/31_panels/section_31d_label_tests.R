# 31_panels/section_31d_label_tests.R
# Does the answer change when every tested peak uses its full width?
# Unit  one tested interval in one label-shuffle family, at fixed target coordinates
# Inputs  31a tested workbooks, 31b masks and compartments, 30d adult lab loops
# Outputs  tables/{label_tests,annotation_widths,label_changes}.tsv and 2E overlap figure
# Working directory  research/R. Rscript 31_panels/section_31d_label_tests.R
#
# "annotation" represents the December 20 archived panel. "full" uses the
# original review's conversion to BED. "live" keeps Peak_Start unchanged as
# in the later lab files. A clipped or rounded plot label is never a model input.

source("31_panels/panel_intervals.R")
source("31_panels/overlap_measures.R")
library(ggplot2)
output <- "31_panels/tables"
books <- readRDS(file.path(output, "paper_peaks.rds"))
regions <- readRDS(file.path(output, "panel_regions.rds"))
mask <- regions$mask
loops <- fread("30_loops/tables/lab_loops.tsv.gz")[age == "adult" & mask == "lab"]
geometries <- c(annotation = "summit", full = "full", live = "archive_full")
seed <- 42L
draws <- 1000000L
arms <- unique_arms(loops, mask, mask_before_merge = FALSE)
# This particular manuscript test masks merged targets. As queries, individual
# anchor coordinates receive the mask before the tests, without merging.
loop_targets <- lapply(arm_targets(arms), unmasked, mask = mask)
arm_universe <- unmasked(arms, mask)
tads <- regions$tads
tad_targets <- list(TAD_up = tads[up == TRUE], TAD_down = tads[down == TRUE],
                    TAD_invariant = tads[!up & !down])
adult_targets <- regions$targets$adult$by_bin
early_targets <- regions$targets$P13$by_bin

# 31d.1  A loss of H2AK119ub at a strengthened loop --------------------------
# Select once from the same workbook at each width. An interval overlapping
# several gained anchors counts once. The comparison includes all other peaks.
ub <- books$adult$K119ub
intersecting <- list()
for (unit in names(geometries)) {
    u <- unmasked(peak_regions(ub, geometries[[unit]]), mask)
    u[, at_gain := hits(u, loop_targets$loops_up)]
    intersecting[[unit]] <- u[, .(source_row, start, end, chrom, down, at_gain, geometry = unit)]
    cat(unit, "tested", nrow(u), "\n")
    print(table(u$down, u$at_gain))
}
examples <- rbindlist(intersecting)
print(examples[source_row == examples[down & at_gain, source_row][1]])
fwrite(examples, file.path(output, "ub_loss_at_gains.tsv.gz"), sep = "\t")

# 31d.2  Preserve the family sizes and draw order for all three panels --------
# Each test conditions on the number selected and the target count in that
# mark's universe. log2OR compares selected with the remaining tested peaks.
# The genomic interval from 19 leave-one-chromosome-out estimates is separate
# from the label-shuffle uncertainty. It is not a replicate interval.
assay_queries <- function(d, assay) {
    setNames(list(d[up == TRUE], d[down == TRUE]), paste0(assay, c("_up", "_down")))
}
omission_range <- function(d, selected, at_target) {
    counts <- by_autosome(cbind(selected & at_target, selected, !selected & at_target, !selected) * 1, d$chrom)
    remaining <- matrix(colSums(counts), nrow = 19L, ncol = 4L, byrow = TRUE) - counts
    estimates <- log_odds(remaining[, 1], remaining[, 2], remaining[, 3], remaining[, 4])
    qt(.975, 18) * sqrt(18 / 19 * sum((estimates - mean(estimates))^2))
}
compare_mark <- function(u, assay, targets, panel, stage, unit) {
    q <- assay_queries(u, assay)
    test <- test_label_family(q, targets, u, seed, draws)
    # Distinguish exact doubled tails and simulated tails explicitly.
    half <- vapply(seq_len(nrow(test)), function(i) {
        sign <- if (endsWith(test$QuerySet[i], "_up")) "up" else "down"
        flag <- hits(u, targets[[test$TargetSet[i]]])
        omission_range(u, u[[sign]], flag)
    }, numeric(1))
    test[, `:=`(chr_lo = log2OR - half, chr_hi = log2OR + half)]
    cbind(data.table(panel, stage, mark = assay, geometry = unit), test)
}
results <- widths <- list()
for (stage in c("adult", "P12")) {
    targets <- if (stage == "adult") c(tad_targets, adult_targets) else early_targets
    panel <- if (stage == "adult") "1C" else "S1F"
    for (mark in names(books[[stage]])) {
        rows <- books[[stage]][[mark]]
        for (kind in c("tested", "up", "down")) {
            use <- switch(kind, tested = rep(TRUE, nrow(rows)), up = rows$sign == 1L, down = rows$sign == -1L)
            x <- peak_regions(rows[use], "summit")
            y <- peak_regions(rows[use], "full")
            widths[[paste(stage, mark, kind)]] <- data.table(stage, assay = mark, set = kind, n = nrow(x),
                staged_matching_full = sum(same_interval(unique(x, by = bed_key), y)),
                staged_401bp = sum(x$end - x$start == 401L), staged_median = median(x$end - x$start),
                full_median = median(y$end - y$start), full_gt_10kb = sum(y$end - y$start > 10000L))
        }
        for (unit in names(geometries)) {
            peak_set <- unmasked(peak_regions(rows, geometries[[unit]]), mask)
            cat(stage, mark, unit, nrow(peak_set), "after masking\n")
            results[[paste(stage, mark, unit)]] <- compare_mark(peak_set, mark, targets, panel, stage, unit)
            if (stage == "adult") {
                results[[paste("loop", mark, unit)]] <- compare_mark(peak_set, mark, loop_targets, "2E", stage, unit)
            }
        }
    }
    tp <- if (stage == "P12") "P13" else "adult"
    results[[paste(stage, "DEG")]] <- compare_mark(regions$genes[[tp]], "DEG", targets, panel, stage, "fixed")
}
results[["DEG_loop"]] <- compare_mark(regions$genes$adult, "DEG", loop_targets, "2E", "adult", "fixed")
# One arm can carry more than one label, so do not use a factor for queries.
anchor_queries <- list(anchors_up = arm_universe[up == TRUE], anchors_down = arm_universe[down == TRUE],
                       anchors_invariant = arm_universe[invariant == TRUE])
results[["loops_PC1"]] <- cbind(data.table(panel = "2E", stage = "adult", mark = "anchors", geometry = "fixed"),
    test_label_family(anchor_queries, adult_targets, arm_universe, seed, draws))
results[["TAD_PC1"]] <- cbind(data.table(panel = "1C", stage = "adult", mark = "TAD", geometry = "fixed"),
    test_label_family(tad_targets, adult_targets, tads, seed, draws))
tests <- rbindlist(results, fill = TRUE)
tests[panel == "2E" & geometry != "fixed", q_24 := p.adjust(exact_p, "BH"), by = geometry]
fwrite(tests, file.path(output, "label_tests.tsv"), sep = "\t", na = "NA")
fwrite(rbindlist(widths), file.path(output, "annotation_widths.tsv"), sep = "\t")

# 31d.3  Compare full-width effects with the annotation-window panel ----------
selected_tests <- tests[geometry != "fixed" & TargetSet != "TAD_invariant"]
published <- selected_tests[geometry == "annotation", .(panel, QuerySet, TargetSet,
                              initial = round(log2OR, 4), q_annotation = padj)]
change <- merge(selected_tests, published, by = c("panel", "QuerySet", "TargetSet"))
change[, sign_diff := sign(initial) != sign(log2OR)]
change[, different_call := (padj < .05) != (q_annotation < .05)]
change[, change_vs_live := log2OR - initial]
print(change[geometry != "annotation", .(cells = .N, shifts = sum(sign_diff),
      calls = sum(different_call), largest = max(abs(change_vs_live))), by = .(panel, geometry)])
print(change[QuerySet == "K119ub_down" & TargetSet == "loops_up",
       .(geometry, observed, n_query, n_universe, log2OR, chr_lo, chr_hi, padj, exact_adj)])
fwrite(change, file.path(output, "label_changes.tsv"), sep = "\t")

# 31d.4  Redraw directly from the saved statistics --------------------------
change <- fread("31_panels/tables/label_changes.tsv")
targets_shown <- c(loops_up = "Gained anchors", loops_down = "Lost anchors",
                   loops_invariant = "Below the loop cutoff")
labels <- c(K27ac_up = "H3K27ac higher", K27ac_down = "H3K27ac lower",
            K27me3_up = "H3K27me3 higher", K27me3_down = "H3K27me3 lower",
            K119ub_up = "H2AK119ub higher", K119ub_down = "H2AK119ub lower",
            ATAC_up = "ATAC higher", ATAC_down = "ATAC lower")
plot_rows <- change[panel == "2E" & geometry != "live"]
plot_rows[, contrast := factor(geometry, levels = c("annotation", "full"),
                               labels = c("Annotation interval", "Full peak"))]
p <- ggplot(plot_rows, aes(log2OR, QuerySet, colour = contrast)) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_errorbar(aes(xmin = chr_lo, xmax = chr_hi), orientation = "y",
                  width = 0, position = position_dodge(width = .44), linewidth = .4) +
    geom_point(position = position_dodge(width = .44), size = 1.8) +
    facet_wrap(~TargetSet, nrow = 1, scales = "free_x", labeller = as_labeller(targets_shown)) +
    scale_y_discrete(labels = labels) +
    scale_colour_manual(values = c("#a85e27", "#23617a")) +
    labs(title = "Overlap of adult chromatin changes with loop anchors",
         subtitle = "Each point compares peaks that changed in the stated direction with all other tested peaks.",
         x = "Log2 odds ratio with 95% chromosome jackknife interval", y = NULL, colour = NULL) +
    theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave("31_panels/figures/widths_2E.pdf", p, width = 10.2, height = 4.9)
cat("Saved label tests and width comparisons under", output, "\n")
