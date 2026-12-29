# 38_gene_contacts/section_38m4_mirror_figure.R
# What does a real distance match look like, and how stable is the gap?
# Unit  an individual CpG in the geometry panel, then a disjoint gene pair
# Inputs  38m1 positions, 38m2 full-precision DNA means, 38m3 correlations
# Outputs  tables/figure_points.tsv, mirror_plot_*.tsv and figures/mirror.pdf
# Working directory  research/R. Rscript 38_gene_contacts/section_38m4_mirror_figure.R

source("38_gene_contacts/review_changes.R")
suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
})
out <- gene_table_dir
figure_dir <- "38_gene_contacts/figures"
dir.create(figure_dir, showWarnings = FALSE)
positions <- readRDS(file.path(out, "direct_mirror.rds"))
annotations <- fread(file.path(out, "mirror_covariates.tsv"))
estimates <- fread(file.path(out, "mirror_test.tsv"))[metric == "F"]
sites <- fread(file.path(out, "mirror_pairs.tsv.gz"))
anchors <- fread(file.path(out, "mirror_anchors.tsv.gz"))
palette <- c("Same gene" = "#00766E", "Other gene" = "#B35610", "Gain peak" = "#723D78")
models <- c(valid = "Unadjusted", all_controls_partial = "Adjusted for context",
            close_expression = "Similar control RNA", RNA_change_partial = "Including RNA change")

# 38m.10  Choose a real pair by proximity to the median geometry ------------
# Neither DNA difference nor RNA is used to pick this example. The original
# view showed 79 kb on either side, clipping the far end of the second gene.
eligible <- annotations[all_defined == TRUE]
d <- positions[match(eligible$peak, peak)]
stopifnot(identical(d$peak, eligible$peak))
traits <- as.matrix(d[, .(n_anchor, n_pairs, mean_radius)])
distance_to_median <- rowSums(abs(log(sweep(traits, 2, apply(traits, 2, median), "/"))))
picked <- which.min(distance_to_median)
example <- d[picked]
write_precise(data.table(peak = d$peak, as.data.table(traits), distance_to_median,
                          selected = seq_len(nrow(d)) == picked), file.path(out, "mirror_plot_selection.tsv"))
print(example[, .(peak, chrom, start, end, center, focal_name, other_name, n_pairs, n_anchor)])
compare <- sites[peak == example$peak]
anchor <- anchors[peak == example$peak]
geometry <- rbind(data.table(arm = "Same gene", pos = compare$same),
                  data.table(arm = "Other gene", pos = compare$neighbor),
                  data.table(arm = "Gain peak", pos = anchor$anchor))
geometry[, kb := (pos - example$center) / 1000]
genes <- data.table(arm = names(palette)[1:2], gene = c(example$focal_name, example$other_name),
    start_bp = c(example$focal_start, example$other_start), end_bp = c(example$focal_end, example$other_end),
    strand = c(example$focal_strand, example$other_strand))
genes[, left := (start_bp - example$center) / 1000]
genes[, right := pmin(78, (end_bp - example$center) / 1000)]
genes[, name := paste0(gene, ifelse(end_bp > example$center + 78000, " (continues)", ""))]
genes[, name_kb := c(-54, 56)]
write_precise(geometry, file.path(out, "mirror_plot_CpGs.tsv"))
write_precise(genes, file.path(out, "mirror_plot_genes.tsv"))
write_precise(example, file.path(out, "mirror_plot_example.tsv"))
geometry_plot <- ggplot() +
    annotate("rect", xmin = (example$start - example$center) / 1000, xmax = (example$end - example$center) / 1000,
             ymin = 0, ymax = .8, fill = palette["Gain peak"], alpha = .17) +
    geom_segment(data = geometry, aes(x = kb, xend = kb, y = 0, yend = .45, colour = arm),
                 linewidth = .28, alpha = .75) +
    geom_segment(data = genes, aes(x = left, xend = right, y = .62, yend = .62, colour = arm),
                 linewidth = 1, arrow = grid::arrow(length = grid::unit(2.5, "mm"), type = "closed")) +
    geom_text(data = genes, aes(x = name_kb, y = .84, label = name, colour = arm), fontface = "italic", size = 4) +
    annotate("text", x = 0, y = .94, label = "H2AK119ub gain", colour = palette["Gain peak"], size = 3.6) +
    annotate("text", x = c(-54, 0, 54), y = -.2,
             label = c(paste("Same gene,", nrow(compare), "CpGs"),
                       sprintf("%s at %.3f Mb", example$chrom, example$center / 1e6),
                       paste("Other gene,", nrow(compare), "CpGs")), size = 3.4) +
    scale_colour_manual(values = palette, guide = "none") +
    scale_x_continuous(breaks = seq(-60, 60, 20)) +
    coord_cartesian(xlim = c(-79, 79), ylim = c(-.35, 1.08)) +
    labs(title = "A   CpGs at matched distances from a measured gain peak",
         x = sprintf("Distance from the mean location of %d peak CpGs (kb, mm10)", nrow(anchor)), y = NULL) +
    theme_classic(base_size = 11) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank())

# 38m.11  Use share of typed modifications and separate batches --------------
# At a gain peak use batch 1 and compare with batch 2 at either side.
# Convert each change to a percentile rank, averaging ties.
points <- d[, .(chrom, peak, focal_gene_id, other_gene_id)]
for (arm in c("anchor", "same", "neighbor")) {
    values <- paired_fields(d, paste0(arm, "_"), 8L)
    fraction <- 100 * values$H / (values$M + values$H)
    change <- adult_batches(fraction)
    set(points, j = paste0(arm, "1"), value = change[, 1])
    set(points, j = paste0(arm, "2"), value = change[, 2])
}
write_precise(points, file.path(out, "figure_points.tsv"))
percentile <- function(x) 100 * (rank(x, ties.method = "average") - .5) / length(x)
scatter <- rbind(data.table(peak = points$peak, arm = "Same gene", x = percentile(points$anchor1),
                            y = percentile(points$same2)),
                 data.table(peak = points$peak, arm = "Other gene", x = percentile(points$anchor1),
                            y = percentile(points$neighbor2)))
labels <- scatter[, .(r = cor(x, y)), by = arm]
scatter[, title := factor(arm, levels = labels$arm, labels = sprintf("%s   r = %.3f", labels$arm, labels$r))]
write_precise(scatter, file.path(out, "mirror_plot_percentiles.tsv"))
scatter_plot <- ggplot(scatter, aes(x, y, colour = arm)) +
    geom_point(alpha = .48, size = .85) +
    facet_wrap(~title, nrow = 1) +
    scale_colour_manual(values = palette, guide = "none") +
    scale_x_continuous(breaks = seq(0, 100, 25)) + scale_y_continuous(breaks = seq(0, 100, 25)) +
    labs(title = "B   Change in 5hmCG share", x = "Gain peak, batch 1 (percentile rank)",
         y = "Comparison CpGs, batch 2\n(percentile rank)") +
    theme_bw(base_size = 10.5) + theme(panel.grid.minor = element_blank())

# 38m.12  Both batch assignments and all eight chromosome intervals ----------
# Requiring similar control RNA changes the eligible population. Its plotted
# comparison uses unadjusted ranks within that smaller group.
forest <- estimates[model %in% names(models)]
forest[, label := sprintf("%s (%d)", models[model], n)]
forest[, row := length(models) + 1L - match(model, names(models))]
forest[, height := row + ifelse(split == "B1_B2", .13, -.13)]
forest[, batch := ifelse(split == "B1_B2", "Peak in batch 1", "Peak in batch 2")]
write_precise(forest, file.path(out, "mirror_plot_intervals.tsv"))
row_titles <- unique(forest[, .(row, label)])[order(row)]
forest_plot <- ggplot(forest, aes(gap, height)) +
    geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_segment(aes(x = genome_lo, xend = genome_hi, yend = height), linewidth = .65, colour = "#14334B") +
    geom_point(aes(fill = batch), shape = 21, size = 2.5, colour = "#14334B") +
    scale_y_continuous(breaks = row_titles$row, labels = row_titles$label, limits = c(.5, 4.5)) +
    scale_fill_manual(values = c("#14334B", "white")) +
    labs(title = "C   Same-gene advantage", x = "Rank correlation, same minus other", y = NULL, fill = NULL) +
    theme_bw(base_size = 10.5) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(), legend.position = "bottom")
figure <- geometry_plot / ((scatter_plot | forest_plot) + plot_layout(widths = c(1.6, 1))) +
    plot_layout(heights = c(.8, 1.2)) +
    plot_annotation(title = "Does 5hmCG share track the gene containing a gain peak?",
        subtitle = sprintf("Adult mutant minus control across %d disjoint gene pairs. Each batch uses two pools per genotype.", nrow(d)),
        caption = "Intervals show variation across chromosome omissions. Pairs in the RNA subsets can differ from those in the full analysis.")
ggsave(file.path(figure_dir, "mirror.pdf"), figure, width = 12, height = 7)
cat("Saved geometry, changes, ranks, omission intervals and the figure for", nrow(d), "gene pairs\n")
