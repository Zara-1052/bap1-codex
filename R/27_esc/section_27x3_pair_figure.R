# 27_esc/section_27x3_pair_figure.R
# How much depends on seeing the second H3K27me3 pair?
# Unit    a genotype contrast or the difference between two weighted event frequencies
# Inputs  27k 50 kb weighted effects and 27x2 one-pair versus two-pair event rates
# Outputs two source tables in tables/thirteen/impact, figures/esc_pair_coverage PDF and PNG
# From research/R in mariner_env run
# Rscript 27_esc/section_27x3_pair_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
source("shared/precision.R")
root <- "27_esc/tables"
out <- file.path(root, "thirteen/impact")
figures <- "27_esc/figures"
dir.create(figures, showWarnings = FALSE)
areas <- c(active_upper = "WT-active", intergenic_upper = "Intergenic")
colors <- c(first = "#286296", second = "#9C670F", paired = "#007461")
arm <- fread(file.path(root, "effects/conway_ev_50_all_effects.tsv.gz"))
events <- fread(file.path(out, "weighted_events.tsv"))

# 1. Follow each pair separately. A negative value means a smaller
# relative H3K27me3 response in the higher H3K36me2 response group.
# The final estimate is the mean of the two fitted log ratios.
ratio <- arm[mark == "tri" & summary == "ratio" & model == "local" & selection %in% names(areas),
             .(selection, contrast, n_site, estimate, low = chr_low, high = chr_high)]
ratio[, c("cohort", "label") := list(c("first","second","paired")[match(contrast, c("EV_1","EV_2","EV"))],
                                   c("Pair 1", "Pair 2", "Mean of pairs")[match(contrast, c("EV_1","EV_2","EV"))])]
ratio[, area := areas[selection]]
print(ratio)
write_precise(ratio, file.path(out, "pair_ratios.tsv"))

# 2. A positive mean does not require gains in both pairs. Each point
# here subtracts the weighted lower-group rate from the higher-group
# rate on the spike-in scale. A missing pair never counts as a gain.
sample <- events[scale == "rx" & measure %in% c("gain", "gain_all")]
single <- sample[measure == "gain", .(selection, cohort = "first", label = "Pair 1 positive",
                                    estimate = 100 * diff_13, low = 100 * chr_low_13, high = 100 * chr_high_13)]
together <- sample[, .(selection, cohort = "paired",
                       label = ifelse(measure == "gain", "Mean positive", "Both positive"),
                       estimate = 100 * diff_14, low = 100 * chr_low_14, high = 100 * chr_high_14)]
rates <- rbind(single, together)
rates[, area := areas[selection]]
print(rates)
write_precise(rates, file.path(out, "pair_gain_rates.tsv"))

# 3. Keep a common zero line, but retain the different uncertainty
# calculations and units for the two quantities.
interval_plot <- function(values, labels, title, x_label) {
  points <- copy(values)
  points[, label := factor(label, levels = rev(labels))]
  points[, area := factor(area, levels = unname(areas))]
  stopifnot(!anyNA(points$label), !anyNA(points$area))
  ggplot(points, aes(x = estimate, y = label, colour = cohort)) +
    geom_vline(xintercept = 0, colour = "#667684", linewidth = .45) +
    geom_segment(aes(x = low, xend = high, yend = label), linewidth = .9, lineend = "round") +
    geom_point(aes(fill = cohort), shape = 21, size = 3.8, stroke = .7, colour = "white") +
    facet_wrap(~area, ncol = 1, strip.position = "top") +
    scale_x_continuous(expand = expansion(mult = .08)) +
    scale_fill_manual(values = colors) + scale_colour_manual(values = colors) +
    labs(title = title, x = x_label, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none", panel.grid.minor = element_blank(),
          panel.grid.major.y = element_blank(), panel.spacing.y = grid::unit(12, "pt"),
          axis.text = element_text(colour = "#2D3846"), strip.text = element_text(hjust = 0, face = "bold"),
          plot.title = element_text(size = 12, face = "bold"), axis.title.x = element_text(size = 10))
}
left <- interval_plot(ratio, c("Pair 1", "Pair 2", "Mean of pairs"),
                      "A    Relative H3K27me3 response", "Difference in log2 KO / WT")
right <- interval_plot(rates, c("Pair 1 positive", "Mean positive", "Both positive"),
                       "B    Frequency of calibrated gains", "Difference in percentage points")
figure <- (left | right) + plot_annotation(
  title = "The intergenic contrast persists across both H3K27me3 pairs",
  subtitle = paste("Higher minus lower H3K36me2 response in 50 kb windows at or above each training set's median H2AK119ub change.",
                   "The 13-file contingency would retain only pair 1. The completed series supplied both pairs.", sep = "\n"),
  caption = paste("Intervals show 95% chromosome uncertainty from omissions in A and resampling in B.",
                  "These intervals describe genomic variation within the E14 empty-vector experiment.", sep = "\n"),
  theme = theme(plot.title = element_text(face = "bold", size = 15), plot.subtitle = element_text(size = 11),
                plot.caption = element_text(size = 10, hjust = 0, colour = "#455569"),
                plot.margin = margin(14, 18, 12, 18)))
ggsave(file.path(figures, "esc_pair_coverage.pdf"), figure, width = 10.4, height = 6.4)
ggsave(file.path(figures, "esc_pair_coverage.png"), figure, width = 10.4, height = 6.4, dpi = 170)
cat("Saved plot data in", out, "and figures in", figures, "\n")
