# 08_pool_models/section_08g_power.R
# Can relative enrichment persist when a model calls many fewer genes?
# Unit: model, modification and interval class in the historical releases.
# Inputs: 08c dispersion and the comparisons in 08d.
# Outputs: 08_pool_models/tables/power_*.tsv, figures/dispersion.pdf
# Working directory: research/R
# Rscript 08_pool_models/section_08g_power.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
source("shared/precision.R")
tables <- "08_pool_models/tables"
figures <- "08_pool_models/figures"
dir.create(figures, recursive = TRUE, showWarnings = FALSE)
read_data <- function(x) data.table::fread(x, data.table = FALSE, na.strings = "NA")
colors <- c(mc = "#006F73", hmc = "#95467C")
labels <- c(mc = "5mCG", hmc = "5hmCG")
names_model <- c(binomial = "Binomial", scaled = "Scaled Wald", edgeR = "edgeR QL",
                 arcsine = "Transformed", unweighted = "Raw fractions", all = "Any increase")

# 1. Group regions by the number of qualifying CpGs before examining
# significance. The fixed Wald model uses dispersion one throughout.
bins <- c("lt50", "50to199", "200to999", "ge1000")
dispersion <- read_data("08_pool_models/historical/P12_genes_published_dispersion.tsv") %>%
  filter(design == "genotype", context %in% bins) %>%
  mutate(category = factor(context, levels = bins,
                           labels = c("<50", "50–199", "200–999", "≥1,000"))) %>%
  select(category, context, mark, n, median_phi)
counts <- bind_rows(read_data(file.path(tables, "P12_exact_tested.tsv")),
                    read_data(file.path(tables, "adult_rounded_tested.tsv"))) %>%
  filter(unit == "genes", subset == "autosomes", model %in% setdiff(names(names_model), "all")) %>%
  mutate(method = factor(model, levels = rev(names(names_model)), labels = rev(names_model)))
risks <- read_data(file.path(tables, "adult_rounded_enrichment.tsv")) %>%
  filter(mark == "mc", selection == "K119ub_Up", model %in% c("binomial", "arcsine", "unweighted", "all")) %>%
  mutate(method = factor(model, levels = rev(names(names_model)), labels = rev(names_model)))
print(dispersion)
print(select(risks, method, events, n, ref_events, ref_n, risk, ref_risk))
write_precise(dispersion, file.path(tables, "power_dispersion.tsv"))
write_precise(counts, file.path(tables, "power_calls.tsv"))
write_precise(risks, file.path(tables, "power_risks.tsv"))

# 2. Keep the two age panels separate. Adult rates here are from the
# rounded extracts that were available before the second release.
a <- ggplot(dispersion, aes(category, median_phi, colour = mark, group = mark)) +
  geom_hline(yintercept = 1, linetype = 2, colour = "grey45") + geom_line(linewidth = 1) + geom_point(size = 2) +
  scale_colour_manual(values = colors, labels = labels) + theme_classic() +
  labs(title = "Variation between P12 pools", x = "CpGs per gene", y = "Median Pearson dispersion", colour = NULL)
plot_counts <- function(data, title) {
  ggplot(data, aes(called, method, fill = mark)) +
    geom_col(position = position_dodge(.8), width = .7) +
    geom_text(aes(label = format(called, big.mark = ",", trim = TRUE)), position = position_dodge(.8),
              hjust = -.08, size = 3) +
    scale_x_continuous(expand = expansion(mult = c(0,.23))) +
    scale_fill_manual(values = colors, labels = labels) + theme_classic() +
    labs(title = title, x = "Gene intervals at q < 0.05", y = NULL, fill = NULL) + guides(fill = "none")
}
b <- plot_counts(filter(counts, stage == "P12"), "P12 genes, exact counts")
d <- plot_counts(filter(counts, stage == "adult"), "Adult genes, rounded fractions")
c <- ggplot(risks, aes(y = method)) +
  geom_segment(aes(x = 100*ref_risk, xend = 100*risk, yend = method), colour = "grey75", linewidth = 1) +
  geom_point(aes(x = 100*ref_risk), shape = 15, colour = "grey40", size = 2.6) +
  geom_point(aes(x = 100*risk), colour = colors["mc"], size = 2.8) +
  labs(title = "Adult 5mCG increases", subtitle = "Circles show H2AK119ub gains. Squares show peaks below cutoff.",
       x = "Peaks with an increase (%)", y = NULL) + theme_classic() +
  theme(plot.subtitle = element_text(size = 9))
combined <- (a + b) / (c + d) + plot_layout(guides = "collect") +
  plot_annotation(title = "Gene calls depend on how the model treats pool variation",
    subtitle = "Four pools per genotype at each age. The dashed line is the fixed binomial dispersion.",
    tag_levels = "A") & theme(legend.position = "bottom")
ggsave(file.path(figures, "dispersion.pdf"), combined, width = 11.6, height = 7.2, device = cairo_pdf)
cat("Saved plot tables in", tables, "and dispersion figure in", figures, "\n")
