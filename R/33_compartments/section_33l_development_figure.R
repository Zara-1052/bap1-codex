# 33_compartments/section_33l_development_figure.R
# Which developmental shifts persist outside selection and at the RNA level?
# Unit  a Hi-C library, a TSS-linked coding gene or an adult RNA library
# Inputs  33f held-out evidence and 33k1 gene atlas and RNA measurements
# Outputs  33_compartments/figures/development.pdf and tables/switch_plot_*.tsv
# Working directory  research/R. Rscript 33_compartments/section_33l_development_figure.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("33_compartments/switch_rna.R")
setDTthreads(1L)
out <- "33_compartments/tables"
figures <- "33_compartments/figures"
dir.create(figures, showWarnings = FALSE)
read_panel <- function(name) release_precision(fread(file.path(out, name)))
folds <- read_panel("held_folds.tsv")
summary <- read_panel("held_summary.tsv")
genes <- read_panel("switch_atlas.tsv")
logs <- read_panel("switch_RNA_sample_log2.tsv")
groups <- c(all = "All marked transitions", higher = "Adult PC1 shift > 0.2", rest = "Adult PC1 shift ≤ 0.2")
colors <- c(ctrl = "#235D91", mut = "#BB4929")
ink <- "#1E3040"

# 33l.1  Average only the assignments in which a library was held out -------
# Each dot summarizes one measured library across 27 rotations. A line
# joins two age means with no pairing of individual animals across ages.
observations <- list()
for (selection in names(groups)) {
    d <- folds[subset == selection]
    for (genotype in names(colors)) for (age in c("young","adult")) {
        column <- paste(age, genotype, sep = "_")
        measured <- paste0("held_", column)
        points <- d[, .(mean_PC1 = mean(get(measured)), rotations = .N), by = .(replicate = get(column))]
        stopifnot(nrow(points) == 3L, all(points$rotations == 27L))
        points[, `:=`(selection = selection, age = age, genotype = genotype)]
        points[, center := as.numeric(age == "adult") + .063 * (genotype == "mut")]
        points[, position := center + .037 * (replicate - 2L)]
        observations[[paste(selection, column)]] <- points
    }
}
dots <- rbindlist(observations)
centers <- dots[, .(PC1 = mean(mean_PC1)), by = .(selection, genotype, age, center)]
print(centers[selection == "higher"])
write_precise(dots, file.path(out, "switch_plot_libraries.tsv"))
write_precise(centers, file.path(out, "switch_plot_trajectories.tsv"))

# 33l.2  For each TSS show the actual workbook contrast. A positive adult
# compartment and a large PC1 shift identify different subsets.
gene_points <- genes[, .(gene, chrom, tss_bin, adult_change, adult, in_A, RNA_reversal, control_age, control_age_padj)]
gene_points[, status := fcase(!in_A, "Mutant PC1 ≤ 0", RNA_reversal, "PC1 > 0 with reversal", default = "PC1 > 0")]
selected <- genes[in_A & RNA_reversal][order(RNA_mut_vs_early_ctrl)]
print(selected[, .(gene, control_age, adult, te_q, RNA_mut_vs_early_ctrl)])
write_precise(gene_points, file.path(out, "switch_plot_genes.tsv"))

# 33l.3  Center adult RNA logs on each gene's five early controls ----------
# The joint size factors place both ages on one scale. The average of
# these log values differs from the fitted adult-only workbook contrast.
selected_logs <- logs[match(selected$gene, gene)]
early <- grep("^young_ctrl", names(logs), value = TRUE)
stopifnot(length(early) == 5L, !anyNA(selected_logs), identical(selected_logs$gene, selected$gene))
baseline <- rowMeans(selected_logs[, ..early])
library_points <- rbindlist(lapply(names(colors), function(group) {
    labels <- grep(paste0("^adult_", group), names(logs), value = TRUE)
    stopifnot(length(labels) == 7L)
    data <- melt(selected_logs, id.vars = "gene", measure.vars = labels, variable.name = "library",
                 value.name = "expression", variable.factor = FALSE)
    data[, gene_index := match(gene, selected$gene)]
    data[, `:=`(genotype = group, early = baseline[gene_index], number = match(library, labels))]
    data[, centered := expression - early]
    data[, center := gene_index - 1L + if (group == "ctrl") -.185 else .185]
    data[, position := center + .036 * (number - 4L)]
    data
}))
library_means <- library_points[, .(mean = mean(centered)), by = .(gene, genotype, center)]
write_precise(library_points, file.path(out, "switch_plot_adult_rna.tsv"))
write_precise(library_means, file.path(out, "switch_plot_adult_means.tsv"))

# 33l.4  Plot each observation and retain both denominators in the caption
theme_figure <- theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
          plot.title = element_text(colour = ink, face = "bold", size = 12),
          plot.subtitle = element_text(colour = "#415666", size = 10),
          legend.position = "bottom", legend.title = element_blank(), text = element_text(colour = ink),
          plot.margin = margin(10,14,10,10))
trajectory_plot <- function(key) {
    line <- centers[selection == key]
    show <- dots[selection == key]
    estimates <- summary[subset == key]
    subtitle <- sprintf("%s–%s bins per split    ·    Change in effect %+.3f",
                        format(estimates$n_min, big.mark = ","), format(estimates$n_max, big.mark = ","), estimates$interaction)
    ggplot(line, aes(center, PC1, colour = genotype, group = genotype)) +
        geom_hline(yintercept = 0, colour = "#8999A6", linetype = "dotted") +
        geom_line(linewidth = .85) +
        geom_point(data = show, shape = 21, colour = "white", size = 3.1,
                   mapping = aes(position, mean_PC1, fill = genotype), show.legend = FALSE) +
        scale_colour_manual(values = colors, labels = c("Control", "Mutant")) +
        scale_fill_manual(values = colors) +
        scale_x_continuous(breaks = c(.03,1.03), labels = c("P13","Adult")) +
        scale_y_continuous(breaks = seq(-.6,.9,.3)) +
        coord_cartesian(xlim = c(-.28,1.33), ylim = c(-.72,.98), expand = FALSE) +
        labs(title = groups[[key]], subtitle = subtitle, x = NULL, y = "Held-out mean PC1") +
        theme_figure
}
top <- wrap_plots(lapply(names(groups), trajectory_plot), nrow = 1) + plot_layout(guides = "collect")
n_genes <- nrow(gene_points)
n_bins <- uniqueN(gene_points, by = c("chrom", "tss_bin"))
per_gene <- ggplot(gene_points, aes(adult_change, adult)) +
    geom_hline(yintercept = 0, colour = "#8999A6", linetype = "dotted") +
    geom_vline(xintercept = .2, colour = "#8999A6", linetype = "dotted") +
    geom_point(aes(fill = status, shape = status), size = 2.7, colour = "white", stroke = .35) +
    scale_fill_manual(values = c("Mutant PC1 ≤ 0" = "#9DB3C3", "PC1 > 0" = "#14776E", "PC1 > 0 with reversal" = "#7E5094")) +
    scale_shape_manual(values = c("Mutant PC1 ≤ 0" = 21, "PC1 > 0" = 21, "PC1 > 0 with reversal" = 23)) +
    coord_cartesian(ylim = c(-1.2,2.6)) +
    labs(title = "Adult RNA at marked gene starts",
         subtitle = sprintf("%d coding genes in %d bins, including repeated bins", n_genes, n_bins),
         x = "Adult PC1 at start, mutant minus control", y = "Adult RNA log₂ fold change") + theme_figure
per_sample <- ggplot(library_points, aes(position, centered, fill = genotype)) +
    geom_hline(yintercept = 0, colour = "#8999A6", linetype = "dotted") +
    geom_point(shape = 21, size = 2.4, stroke = .25, colour = "white") +
    geom_segment(data = library_means, aes(x = center - .14, xend = center + .14, y = mean, yend = mean),
                 inherit.aes = FALSE, linewidth = .55, colour = ink) +
    scale_fill_manual(values = colors, labels = c("Control", "Mutant")) +
    scale_x_continuous(breaks = seq_len(nrow(selected)) - 1L, labels = selected$gene) +
    coord_cartesian(xlim = c(-.56,6.56), ylim = c(-2.51,1.49)) +
    labs(title = "RNA reversals with positive adult mutant PC1",
         subtitle = "Seven adult libraries per group, centered on each gene’s early control mean",
         x = NULL, y = "Relative log₂(normalized count + 1)") +
    theme_figure + theme(axis.text.x = element_text(face = "italic"))
declining <- with(genes, control_age < 0 & control_age_padj < .05)
caption <- sprintf(paste0("Each Hi-C dot averages one library across its held-out splits. A reversal requires a control decline with age and higher adult mutant RNA, both at adjusted P < 0.05.\n",
        "Of %d declining genes, %d have positive adult mutant PC1 and %d also reverse. Early RNA was measured at P11–P12. The two RNA contrasts share adult controls."),
        sum(declining), sum(declining & genes$in_A), nrow(selected))
figure <- (top / (per_gene | per_sample)) +
    plot_annotation(title = "Marked regions follow different developmental trajectories",
                    subtitle = "Control PC1 moves from positive at P13 to negative in adults. Selection and evaluation use separate Hi-C libraries.",
                    caption = caption, tag_levels = "A",
                    theme = theme(plot.title = element_text(face = "bold", size = 17, colour = ink),
                                  plot.subtitle = element_text(size = 11), plot.caption = element_text(hjust = 0, size = 9))) &
    theme(legend.position = "bottom")
path <- file.path(figures, "development.pdf")
ggsave(path, figure, width = 14.2, height = 9.1, device = cairo_pdf)
cat("Saved", path, "\n")
