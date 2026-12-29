# 09_endpoint_effects/section_09d_peak_and_gene_figures.R
# Are adult DNA effects common at H2AK119ub gains? How often do genes
# with reciprocal changes have evidence for a nearly fixed total?
# Unit: adult peak / gene and four sex-by-batch pool comparisons.
# Inputs: 07c counts, 08b/e and 09a/c tests at historical and corrected coordinates.
# Outputs: 09_endpoint_effects/figures/ and tables/plot_*.tsv. Historical
# figures and their data stay in 09_endpoint_effects/historical/.
# Working directory: research/R
# Rscript 09_endpoint_effects/section_09d_peak_and_gene_figures.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})
source("shared/precision.R")
tables <- "09_endpoint_effects/tables"
figures <- "09_endpoint_effects/figures"
historical <- "09_endpoint_effects/historical"
for (folder in c(historical, figures)) dir.create(folder, recursive = TRUE, showWarnings = FALSE)
read_data <- function(file) data.table::fread(file, data.table = FALSE, check.names = FALSE, na.strings = "NA")
ids <- read.delim("07_regional_counts/tables/adult_samples.tsv")$sample_id
marks <- c("mc","hmc","modc")
colors <- c(mc = "#076F73", hmc = "#994776", modc = "#263D58")
names_mark <- c(mc = "5mCG", hmc = "5hmCG", modc = "Total modified CG")
status <- c("K119ub_Down","K119ub_Invariant","K119ub_Up")
labels <- c("Loss","Below cutoff","Gain")
pool_names <- c("F1","F2","M1","M2")

# 1. In one peak group, compare how many estimates are positive with
# how many increases are supported. The middle 80% of effects describes
# the population of peaks. Each paired pool mean uses that same population.
summarize_peaks <- function(x, tests, label, mark) {
  member <- x[x$Annotation == label, ]
  k <- tests[tests$mark == mark, ]
  j <- match(member$source_idx, k$source_idx)
  stopifnot(!anyNA(j), !anyDuplicated(j))
  y <- as.matrix(member[paste0(ids, "_", mark)]) / as.matrix(member[paste0(ids, "_total_c")]) * 100
  delta <- rowMeans(y[, 5:8]) - rowMeans(y[, 1:4])
  effects <- colMeans(y)[5:8] - colMeans(y)[1:4]
  stopifnot(max(abs(k$delta[j] - delta)) < 1e-8, abs(mean(effects) - mean(delta)) < 1e-9)
  called <- k$q[j] < .05
  data.frame(group = label, mark, n = length(j), positive = sum(delta > 1e-7), negative = sum(delta < -1e-7),
     higher = sum(called & k$beta[j] > 0), lower = sum(called & k$beta[j] < 0),
     median = median(delta), mean = mean(delta), q10 = unname(quantile(delta, .1)),
     q90 = unname(quantile(delta, .9)), as.list(setNames(effects, pool_names)))
}
x <- readRDS("07_regional_counts/tables/adult_peaks.rds")
x <- filter(x, eligible)
models <- read_data(file.path(tables, "adult_peaks_effects.tsv.gz")) %>% rename(delta = effect)
print(summarize_peaks(x, models, "K119ub_Up", "modc"))

# 2. Overflow bins at both ends retain all genes. Keep the exact left
# and right limits, including the two open tails, alongside the frequency.
bin_gene_effects <- function(values) {
  edges <- seq(-4.25, 6.25, by = .25)
  index <- findInterval(pmax(-4.25, pmin(6.125, values)), edges)
  n <- tabulate(index, length(edges) - 1L)
  edges[c(1, length(edges))] <- c(-Inf, Inf)
  stopifnot(sum(n) == length(values))
  data.frame(left = head(edges, -1), right = tail(edges, -1), n)
}
versions <- read_data(file.path(tables, "equivalence.tsv"))
for (version in c("restored","archived")) {
  current <- version == "restored"
  save_to <- if (current) tables else historical
  if (!current) {
    x <- read_data("07_regional_counts/historical/adult_peaks_records.tsv.gz")
    models <- read_data("08_pool_models/historical/peaks_sex_batch_models.tsv.gz") %>%
      filter(method == "edgeR", mark %in% marks)
  }
  groups <- list()
  for (label in status) for (mark in marks)
    groups[[paste(label,mark)]] <- summarize_peaks(x, models, label, mark)
  panel <- bind_rows(groups)
  y <- if (current) filter(read_data(file.path(tables,"gene_equivalence.tsv.gz")), new_joint) else
    filter(read_data("08_pool_models/tables/genes_sex_batch_equivalence.tsv.gz"), edge_opposed)
  histogram <- bin_gene_effects(y$modc_delta)
  tests <- versions[versions$version == version, ]
  stopifnot(all(tests$n == nrow(y)))
  write_precise(panel, file.path(save_to, "plot_peaks.tsv"))
  write_precise(histogram, file.path(save_to, "plot_gene_counts.tsv"))
  write_precise(tests, file.path(save_to, "plot_margin_tests.tsv"))
}

# 3. Plot only from the saved summaries. Bars below zero represent a
# decrease. The final panel is an average of within-stratum pool contrasts.
peak_figure <- function(panel, subtitle) {
  n <- panel$n[match(status, panel$group)]
  categories <- paste0(labels, "\n", format(n, big.mark = ",", trim = TRUE))
  panel$peak <- factor(panel$group, levels = status, labels = categories)
  panel$mark <- factor(panel$mark, levels = marks)
  base <- ggplot(panel, aes(peak, group = mark)) + theme_classic(base_size = 11) +
    theme(plot.title = element_text(size = 12)) + labs(x = NULL)
  dodge <- position_dodge(width = .75)
  fill <- scale_fill_manual(values = colors, labels = names_mark, name = NULL)
  color <- scale_colour_manual(values = colors, labels = names_mark, name = NULL)
  a <- base + geom_col(aes(y = 100 * positive/n, fill = mark), position = dodge, width = .68) +
    geom_text(aes(y = 100 * positive/n, label = sprintf("%.0f%%", 100 * positive/n)), position = dodge,
              vjust = -.25, size = 2.8) + fill + scale_y_continuous(expand = expansion(mult = c(0,.12))) +
    labs(y = "Peaks with an increase (%)", title = "Any positive estimate")
  b <- base + geom_col(aes(y = 100 * higher/n, fill = mark), position = dodge, width = .68) +
    geom_col(aes(y = -100 * lower/n, fill = mark), position = dodge, width = .68) +
    geom_hline(yintercept = 0) + fill + guides(fill = "none") +
    labs(y = "Decrease or increase (%)", title = "Supported changes at q < 0.05")
  c <- base + geom_hline(yintercept = 0, colour = "grey65") +
    geom_pointrange(aes(y = median, ymin = q10, ymax = q90, colour = mark), position = dodge) + color +
    labs(y = "DNA change (points)", title = "Peak median and 10th–90th percentiles") + guides(colour = "none")
  long <- tidyr::pivot_longer(panel, all_of(pool_names), names_to = "pool", values_to = "delta")
  d <- base + geom_hline(yintercept = 0, colour = "grey65") +
    geom_point(data = long, aes(y = delta, colour = mark, shape = pool), position = dodge, size = 2.2) +
    geom_point(aes(y = mean, colour = mark), shape = 95, size = 7, position = dodge) +
    color + labs(y = "Mutant minus control (points)", title = "Four pool contrasts and their mean", shape = "Stratum") +
    guides(colour = "none")
  (a + b) / (c + d) + plot_layout(guides = "collect") +
    plot_annotation(title = "Adult DNA changes by H2AK119ub status", subtitle = subtitle,
      caption = "H2AK119ub groups use the same 40,497 tested peaks. Total modification includes untyped calls.",
      tag_levels = "A") & theme(legend.position = "bottom")
}

# 4. The shaded region describes observed estimates only. The stacked
# bars require support for both equivalence limits after BH adjustment.
gene_figure <- function(histogram, tests, subtitle) {
  histogram$midpoint <- seq(-4.125, 6.125, .25)
  one <- tests[tests$margin == 1, ]
  a <- ggplot(histogram, aes(midpoint, n)) +
    annotate("rect", xmin = -1, xmax = 1, ymin = -Inf, ymax = Inf, fill = "#D9EEE6") +
    geom_col(width = .23, fill = "#286877") + geom_vline(xintercept = 0, linetype = 2) +
    scale_x_continuous(breaks = c(-4.125,-2,0,2,4,6.125), labels = c("<−4","−2","0","2","4","≥6")) +
    labs(title = "Observed total change", x = "Mutant minus control (percentage points)", y = "Genes",
         subtitle = sprintf("%s estimates inside ±1 point", format(one$point_inside, big.mark = ","))) +
    theme_classic()
  long <- tidyr::pivot_longer(tests, c(below, equivalent, above, unresolved), names_to = "call", values_to = "genes") %>%
    mutate(call = factor(call, levels = c("below","equivalent","above","unresolved")),
           threshold = factor(margin, levels = c(2, 1, .5), labels = c("±2", "±1", "±0.5")))
  b <- ggplot(long, aes(genes, threshold, fill = call)) +
    geom_col(width = .64, position = position_stack(reverse = TRUE)) +
    geom_text(aes(label = ifelse(genes > 440, format(genes, big.mark = ",", trim = TRUE), ""),
                  colour = call == "unresolved"), position = position_stack(vjust = .5, reverse = TRUE), size = 3) +
    scale_fill_manual(values = c("#286877","#307848","#AC472E","#DDE5EB"),
                      labels = c("Below","Inside","Above","Unresolved")) +
    scale_colour_manual(values = c("white","#18252F"), guide = "none") +
    labs(title = "Equivalent at q < 0.05", y = "Margin (points)", x = "Genes", fill = NULL,
         subtitle = sprintf("%s genes supported inside ±1 point", format(one$equivalent, big.mark = ","))) +
    theme_classic() + theme(legend.position = "bottom")
  (a + b) + plot_layout(widths = c(1,1.15)) + plot_annotation(
    title = "Does a gain in 5mCG offset the loss of 5hmCG?",
    subtitle = paste(format(one$n, big.mark = ","), "adult genes with opposing calls.", subtitle),
    tag_levels = "A")
}
for (version in c("restored","archived")) {
  source_dir <- if (version == "restored") tables else historical
  destination <- if (version == "restored") figures else historical
  note <- if (version == "restored") "Restored intervals" else "Historical intervals"
  peaks <- read_data(file.path(source_dir, "plot_peaks.tsv"))
  bins <- read_data(file.path(source_dir, "plot_gene_counts.tsv"))
  tests <- read_data(file.path(source_dir, "plot_margin_tests.tsv"))
  ggsave(file.path(destination, "peak_changes.pdf"), peak_figure(peaks, note),
         width = 10.4, height = 7.4, device = cairo_pdf)
  ggsave(file.path(destination, "equivalence.pdf"), gene_figure(bins, tests, note),
         width = 10.6, height = 4.8, device = cairo_pdf)
  cat("Saved both figures in", destination, "\n")
}
