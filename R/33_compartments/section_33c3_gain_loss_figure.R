# 33_compartments/section_33c3_gain_loss_figure.R
# How much does reversing the two labels change the panel?
# Unit  one control PC1 value per 25 kb bin in 33c2
# Inputs  33_compartments/tables/direction_bins.tsv
# Outputs  33_compartments/tables/direction_plot*.tsv and figures/4G_*.pdf
# Working directory  research/R. Rscript 33_compartments/section_33c3_gain_loss_figure.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
source("shared/precision.R")
setDTthreads(1L)
out <- "33_compartments/tables"
figures <- "33_compartments/figures"
dir.create(figures, showWarnings = FALSE)
bins <- fread(file.path(out, "direction_bins.tsv"))
palette <- c(gain = "#ae3c2b", loss = "#30679c")

# 33c3.1  Give both versions the same bin membership and PC1 values --------
levels_age <- c("P13", "adult")
panel <- rbindlist(list(corrected = bins[, .(timepoint, chrom, start, PC1_ctrl, group = corrected_direction)],
       historical = bins[, .(timepoint, chrom, start, PC1_ctrl,
                        group = fifelse(source_direction == "up", "gain", "loss"))]), idcol = "version")
panel[, x := 2 * (match(timepoint, levels_age) - 1) + .8 * (group == "loss")]
stats <- panel[, .(bins = .N, lower = quantile(PC1_ctrl, .25), center = median(PC1_ctrl),
                   upper = quantile(PC1_ctrl, .75)), by = .(version, timepoint, group, x)]
print(stats)
write_precise(stats, file.path(out, "direction_plot_stats.tsv"))
write_precise(panel, file.path(out, "direction_plot_points.tsv"))

# 33c3.2  Recreate the original Gaussian density at 100 PC1 positions ------
# Scott's bandwidth uses the sample SD times n^(-1/5). Each violin has
# the same maximum width. Neither height nor area is a count of bins.
violin <- function(pc1, center) {
    y <- seq(min(pc1), max(pc1), length.out = 100L)
    bandwidth <- sd(pc1) * length(pc1)^(-1/5)
    density <- vapply(y, function(position) mean(dnorm(position, mean = pc1, sd = bandwidth)), numeric(1))
    radius <- .38 * density / max(density)
    data.table(position = c(center - radius, center + rev(radius)), pc1 = c(y, rev(y)),
               density = c(density, rev(density)), bandwidth = bandwidth)
}
shape <- panel[, violin(PC1_ctrl, x[1]), by = .(version, timepoint, group, x)]
write_precise(shape, file.path(out, "direction_plot_density.tsv"))

# 33c3.3  Show the corrected labels and a clearly marked historical copy ----
for (variant in c("corrected", "historical")) {
    title <- if (variant == "corrected") "H3K27me3 changes by control compartment" else
            "Historical Figure 4G with REVERSED labels"
    z <- stats[version == variant]
    p <- ggplot() +
        geom_hline(yintercept = 0, linetype = "dotted", colour = "#626d79") +
        geom_polygon(data = shape[version == variant],
                     aes(position, pc1, fill = group, group = x), alpha = .65) +
        geom_segment(data = z, aes(x = x, xend = x, y = lower, yend = upper), linewidth = .65) +
        geom_point(data = z, aes(x, center), shape = 21, size = 2.3, fill = "white") +
        geom_text(data = z, aes(x, 2.12, label = format(bins, big.mark = ","), colour = group),
                  size = 3.25, show.legend = FALSE) +
        scale_fill_manual(values = palette, labels = c("Gain in mutant", "Loss in mutant")) +
        scale_colour_manual(values = palette) +
        scale_x_continuous(breaks = c(.4, 2.4), labels = c("P12 / P13", "Adult")) +
        coord_cartesian(xlim = c(-.56, 3.36), ylim = c(-1.63, 2.29), expand = FALSE) +
        labs(x = NULL, y = "Control PC1 at 25 kb  (positive = A)", title = title, fill = NULL,
             caption = "Each bin has a differential peak at FDR < 0.05.\nDots and bars mark medians and interquartile ranges.") +
        theme_classic(base_size = 10) +
        theme(legend.position = "top", plot.caption = element_text(hjust = .5),
              plot.title = element_text(face = "bold", size = 11))
    file <- file.path(figures, paste0("4G_", variant, ".pdf"))
    ggsave(file, p, width = 5.1, height = 4.7)
    cat("Saved", file, "\n")
}
