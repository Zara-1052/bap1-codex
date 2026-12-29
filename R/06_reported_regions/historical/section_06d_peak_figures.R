# 06_reported_regions/historical/section_06d_peak_figures.R
# How were the original section 102 peak tests displayed?
# Unit: full-width adult H2AK119ub peak or its per-library measurement.
# Inputs: all section 06c source tables.
# Output: 06_reported_regions/historical/section102/peak_panels.pdf
# Working directory: research/R
# Rscript 06_reported_regions/historical/section_06d_peak_figures.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})
base <- "06_reported_regions/historical/section102"
read_data <- function(file) data.table::fread(file.path(base,file), na.strings = "NA", data.table = FALSE)
tests <- readRDS(file.path(base, "peak_tests.rds"))
paired <- read_data("peak_pairs.tsv.gz")
colors <- c("K119ub Gained" = "#724AA1", "K119ub Lost" = "#19826C", Invariant = "#9DAAB4")
clean <- theme_classic(base_size = 11) + theme(legend.position = "bottom", plot.title = element_text(size = 12))
zero <- geom_hline(yintercept = 0, colour = "grey55", linewidth = .35)
center <- geom_vline(xintercept = 0, colour = "grey55", linewidth = .35)

# 1. Counts, test statistics and extracted per-library values. The
# significance cutoff and direction labels are the ones in the release.
summary <- read_data("peak_dmr_summary.tsv") %>%
  tidyr::pivot_longer(c(n_hyper,n_hypo), names_to = "direction", values_to = "n")
a <- ggplot(summary, aes(k119ub_category, n, fill = direction)) +
  geom_col(position = "dodge", width = .75) + facet_wrap(~ modification) +
  scale_fill_manual(values = c("#9F4769","#147775"), labels = c("Increase","Decrease")) +
  labs(title = "102a  ·  Original calls by peak class", y = "Peaks at q < 0.05", x = NULL, fill = NULL) + clean
b <- ggplot(arrange(tests, k119ub_category != "Invariant"), aes(100 * delta, minus_log_q, colour = k119ub_category)) +
  geom_point(size = .18, alpha = .4) + geom_hline(yintercept = -log10(.05), linetype = 2) +
  facet_wrap(~ modification, scales = "free_y") + scale_colour_manual(values = colors, guide = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  labs(title = "102b  ·  Point estimates and q values", x = "Mutant minus control (points)",
       y = "−log10(q), capped at 300", colour = NULL) + clean
library_means <- read_data("library_means.tsv")
c <- ggplot(library_means, aes(condition, mean_frac, fill = condition)) +
  geom_boxplot(width = .55, outlier.shape = NA) +
  geom_point(position = position_jitter(width = .12, height = 0, seed = 106), size = 1.5) +
  facet_grid(modification ~ k119ub_category, scales = "free_y") +
  scale_fill_manual(values = c("#94BAD3","#DE956C"), guide = "none") + clean +
  labs(title = "102c  ·  Rounded extracts, including untested regions", x = NULL, y = "Mean fraction per library")
violin <- function(x, title) {
  ggplot(x, aes(k119ub_category, 100 * delta, fill = k119ub_category)) +
    geom_violin(scale = "width") + geom_boxplot(width = .15, fill = "white", outlier.size = .25) +
    facet_wrap(~ modification, scales = "free_y") + zero + scale_fill_manual(values = colors, guide = "none") +
    labs(x = NULL, y = "Mutant minus control (points)", title = title) + clean
}
d <- violin(filter(tests, significant), "102d  ·  Peaks with a differential DNA call")
g <- violin(read_data("extract_deltas.tsv.gz"), "102g  ·  Extracted peaks measured in both genotypes")

# 2. Show conditional odds and sign quadrants for each of the original
# gene-overlap populations. Each panel has its own eight-test BH family.
forest <- function(file, title) {
  x <- read_data(file) %>% mutate(change = paste(modification,
    if_else(direction == "Hypermethylated", "increase", "decrease")))
  ggplot(x, aes(OR, change, colour = target_category, shape = padj < .05)) +
    geom_vline(xintercept = 1, linetype = 2) +
    geom_pointrange(aes(xmin = ci_lo, xmax = ci_hi, group = target_category),
                    position = position_dodge(width = .5)) + scale_x_log10() +
    scale_colour_manual(values = colors, guide = guide_legend(override.aes = list(size = 2, alpha = 1))) + clean +
    labs(title = title, x = "Conditional odds ratio (95% CI)", y = NULL, colour = NULL, shape = "BH < 0.05")
}
# A log axis cannot display a zero reference. The forest uses only unity.
scatter <- function(x, title) {
  ggplot(arrange(x, k119ub_category != "Invariant"), aes(100 * mc_diff,100 * hmc_diff, colour = k119ub_category)) +
    geom_point(size = .25, alpha = .35) + zero + center + scale_colour_manual(values = colors, guide = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    labs(title = title, x = "5mCG change (points)", y = "5hmCG change (points)", colour = NULL) + clean
}
overlap <- read_data("annotation_overlap.tsv")
h <- ggplot(overlap, aes(pct_overlap, annotation, fill = k119ub_category)) +
  geom_col(position = "dodge", width = .74) + scale_fill_manual(values = colors) + clean +
  labs(title = "102h  ·  Historical inclusive overlaps", x = "Peaks overlapping each annotation (%)",
       y = NULL, fill = NULL)

# 3. Log ratios require positive fold changes for both DNA marks.
# The linear slope and R² are calculated on the original fraction scale.
fold <- read_data("log_folds.tsv.gz")
stats <- read_data("regression.tsv")
strip <- setNames(sprintf("%s\nrho = %.3f  ·  R² = %.3f  ·  slope = %.3f", stats$k119ub_category,
                         stats$rho, stats$r2, stats$slope), stats$k119ub_category)
j <- ggplot(fold, aes(mc_log2,hmc_log2, colour = k119ub_category)) +
    geom_point(alpha = .24, size = .25) + zero + center + scale_colour_manual(values = colors, guide = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    labs(title = "102j  ·  Ratio of mutant to control", x = "log2 5mCG ratio", y = "log2 5hmCG ratio", colour = NULL) + clean
k <- ggplot(arrange(paired, k119ub_category != "Invariant"), aes(ub_fold, mc_diff, colour = k119ub_category)) +
    geom_point(alpha = .28, size = .25) + zero + center + scale_colour_manual(values = colors, guide = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    labs(title = "102k  ·  Peak-level association", x = "H2AK119ub log2 fold change",
         y = "5mCG change (fraction)", colour = NULL) + clean
path <- file.path(base, "peak_panels.pdf")
grDevices::cairo_pdf(path, width = 10, height = 8, onefile = TRUE)
print(a / b)
print(c / d)
print(forest("enrichment_fisher.tsv","102e  ·  All tested peaks") / scatter(paired,"102f  ·  Joint DNA responses"))
print(g / h)
print(forest("genebody_enrichment_fisher.tsv","102i  ·  Overlaps a gene") /
      scatter(filter(paired, gene_body), "Responses in gene-overlapping peaks"))
print(forest("outside_genebody_enrichment_fisher.tsv","102l  ·  Outside gene bodies") /
      scatter(filter(paired, !gene_body), "Responses outside gene bodies"))
print(j / (j + facet_wrap(~ k119ub_category) + guides(colour = "none")))
print(k / (k + facet_wrap(~ k119ub_category, labeller = as_labeller(strip)) +
             geom_smooth(method = "lm", formula = y ~ x, colour = "black", se = FALSE, linewidth = .55) +
             guides(colour = "none")))
# The two final pages keep the original peak tests and restrict only the
# displayed population. Each row links by both endpoints and chromosome.
for (inside in c(TRUE, FALSE)) {
  shown <- semi_join(tests, paired[paired$gene_body == inside, ], by = c("chrom","start","end"))
  heading <- if (inside) "102i  ·  Peaks overlapping genes" else "102l  ·  Peaks outside gene bodies"
  print(ggplot(shown, aes(100 * delta, minus_log_q, colour = k119ub_category)) +
    geom_point(size = .28, alpha = .5) + geom_hline(yintercept = -log10(.05), linetype = 2) +
    facet_wrap(~modification, scales = "free_y", ncol = 1) +
    scale_colour_manual(values = colors, guide = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    labs(title = heading, x = "Mutant minus control (points)", y = "−log10(q), capped at 300", colour = NULL) + clean)
}
dev.off()
cat("Saved ten pages to", path, "\n")
