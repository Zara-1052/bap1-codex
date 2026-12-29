# 40_spatial/section_40g_position_figures.R
# What does the spatial contrast look like and how do the pools vary?
# Unit: measured summit per 100 bp bin or a library mean on fixed peaks.
# Inputs: 40b paired summaries and 40d complete ATAC profiles.
# Outputs: 40_spatial/figures/{paired_profiles,development}.pdf,
# tables/{plotted_bins,plotted_pools,plotted_means,documented_profile}.tsv.gz.
# Working directory: research/R
# Rscript 40_spatial/section_40g_position_figures.R

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(patchwork)
})
source("shared/precision.R")
tables <- "40_spatial/tables"
figures <- "40_spatial/figures"
dir.create(figures, showWarnings = FALSE, recursive = TRUE)
profiles <- data.table::fread(file.path(tables,"atac_profiles.tsv.gz"), data.table = FALSE)
pool_data <- data.table::fread(file.path(tables,"paired_libraries.tsv"), data.table = FALSE)
fit <- data.table::fread(file.path(tables,"paired_estimates.tsv"), data.table = FALSE)
colors <- c(control = "#21678C", mutant = "#BD4E25")
chemistry <- c(mc = "#006D71", hmc = "#A83D70", sum = "#253F56")
labels <- c(mc = "5mCG", hmc = "5hmCG", sum = "Typed sum")
directions <- c("loss","gain")

# 1. The historical sequence of bin starts includes +2450. That last
# interval lies entirely beyond the documented +2449 bp endpoint.
# Save both definitions. The original plotted centers ended at +2400.
documented <- filter(profiles, distance >= -2400 & distance <= 2400)
outside <- anti_join(profiles, documented, by = c("group","unit","mark","subset","distance"))
print(count(outside, distance))
write_precise(documented, file.path(tables, "documented_profile.tsv.gz"))
write_precise(outside, "40_spatial/historical/additional_bin.tsv.gz")
curves <- documented %>% filter(subset == "primary", unit == "peak", group %in% directions) %>%
  mutate(kb = distance / 1000)
pools <- pool_data %>% filter(assay == "atac", subset == "primary", region %in% c("core","flank"),
                              group %in% directions) %>%
  mutate(stage = factor(stage, c("P12","adult")), region = factor(region, c("core","flank")),
         mark = factor(mark, names(labels), labels), condition = factor(condition, c("control","mutant"))) %>%
  group_by(group, region, stage, condition, mark) %>%
  mutate(offset = seq(-.085, .085, length.out = n())) %>% ungroup()
means <- pools %>% group_by(group, region, stage, condition, mark) %>%
  summarise(value = mean(value), n_peaks = first(n), n_pools = n(), .groups = "drop")
stopifnot(all(means$n_pools == 4L))
write_precise(curves, file.path(tables, "plotted_bins.tsv.gz"))
write_precise(pools, file.path(tables, "plotted_pools.tsv.gz"))
write_precise(means, file.path(tables, "plotted_means.tsv.gz"))

# 2. Profile bins can have different contributing peaks. The lower comparison
# instead fixes the peak set and uses one central or flank mean per pool.
shade <- data.frame(xmin = c(-2,-.2,.5), xmax = c(-.5,.2,2), fill = c("#E4EEF4","#FCEDC8","#E4EEF4"))
position_base <- function() {
  ggplot() + geom_rect(data = shade, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
                       fill = shade$fill) +
    scale_x_continuous(breaks = -2:2, expand = expansion(mult = 0)) +
    coord_cartesian(xlim = c(-2.4, 2.4)) + theme_classic(base_size = 11)
}
levels <- contrasts <- samples <- list()
for (direction in directions) {
  traces <- filter(curves, group == direction)
  central <- traces %>% filter(mark == "hmc") %>%
    select(kb, control = adult_ctrl, mutant = adult_mut) %>%
    tidyr::pivot_longer(-kb, names_to = "condition", values_to = "value")
  observed <- filter(pools, group == direction, mark == "5hmCG", stage == "adult")
  avg <- filter(means, group == direction, mark == "5hmCG", stage == "adult")
  summaries <- fit %>% filter(assay == "atac", subset == "primary", effect == "adult", group == direction,
                               mark == "hmc", region %in% c("core","flank"))
  for (gt in names(colors)) {
    d <- filter(avg, condition == gt)
    y <- summaries[[paste0("adult_", if (gt == "control") "ctrl" else "mut")]]
    stopifnot(max(abs(d$value - y[match(d$region, summaries$region)])) < 1e-9)
  }
  n <- unique(avg$n_peaks)
  title <- paste(if (direction == "loss") "Less accessible" else "More accessible",
                 "in mutant ·", format(n, big.mark = ","), "peaks")
  levels[[direction]] <- position_base() +
    geom_line(data = central, aes(kb, value, colour = condition), linewidth = .95) +
    expand_limits(y = c(0,34)) + scale_colour_manual(values = colors, labels = c("Control","Mutant")) +
    labs(title = title, x = NULL, y = "Adult 5hmCG (%)", colour = NULL) +
    theme(plot.title = element_text(size = 12))
  contrasts[[direction]] <- position_base() +
    geom_ribbon(data = traces, aes(kb, ymin = lo, ymax = hi, fill = mark), alpha = .13) +
    geom_hline(yintercept = 0, colour = "grey50") +
    geom_line(data = traces, aes(kb, delta, colour = mark, linetype = mark), linewidth = .84) +
    scale_colour_manual(values = chemistry, labels = labels) +
    scale_linetype_manual(values = c(mc = "solid", hmc = "solid", sum = "dashed"), labels = labels) +
    scale_fill_manual(values = chemistry, guide = "none") +
    labs(title = if (direction == "loss") "Changes by position" else "Changes by position, closer scale",
         x = "Distance from summit (kb)", y = "Mutant minus control (points)", colour = NULL, linetype = NULL) +
    theme(plot.title = element_text(size = 12))
  at <- function(region, condition) as.numeric(region) + ifelse(condition == "control", -.17, .17)
  annotations <- observed %>% group_by(region) %>% summarise(y = max(value) + 2.4, .groups = "drop") %>%
    mutate(text = sprintf("%+.2f points", summaries$delta[match(region, summaries$region)]))
  samples[[direction]] <- ggplot() +
     geom_point(data = observed, aes(at(region, condition) + offset, value, colour = condition), size = 2.2) +
     geom_point(data = avg, aes(at(region, condition), value, colour = condition), shape = 95, size = 10) +
     geom_text(data = annotations, aes(as.numeric(region), y, label = text), size = 3.2) +
     scale_x_continuous(breaks = 1:2, labels = c("Center","Flanks"), limits = c(.5,2.5)) +
     scale_colour_manual(values = colors, guide = "none") + expand_limits(y = c(0,33)) +
     labs(x = NULL, y = "Adult 5hmCG (%)") + theme_classic(base_size = 11)
}
profile_plot <- wrap_plots(c(levels, contrasts, samples), ncol = 2, guides = "collect") +
   plot_annotation(tag_levels = "A", title = "5hmCG responses differ between centers and flanks",
    subtitle = "Gold marks ±200 bp. Blue marks the flanks 0.5–2 kb away. Shaded curves have pointwise 95% pool intervals.",
    caption = "Dots show the four DNA pools. Horizontal lines mark their mean. The typed sum excludes unclassified modification.") &
   theme(legend.position = "bottom")
ggsave(file.path(figures,"paired_profiles.pdf"), profile_plot, width = 10.3, height = 9.6, device = cairo_pdf)

# 3. Keep the adult ATAC loss set fixed at both ages. Lines join means,
# not the individual mice. The two ages come from separate cohorts.
development <- ggplot(filter(pools, group == "loss"), aes(colour = condition)) +
  geom_point(aes(as.numeric(stage) + ifelse(condition == "control", -.1, .1) + offset, value), size = 1.8) +
  geom_line(data = filter(means, group == "loss"), aes(as.numeric(stage) + ifelse(condition == "control", -.1, .1), value, group = condition), linewidth = .8) +
  facet_wrap(vars(region,mark), ncol = 3, scales = "free_y",
             labeller = labeller(region = as_labeller(c(core = "Center", flank = "Flanks")))) +
  scale_colour_manual(values = colors, labels = c("Control","Mutant")) +
  scale_x_continuous(breaks = 1:2, labels = c("P12","Adult"), limits = c(.7,2.3)) +
  labs(title = "Adult mutants have more 5mCG and 5hmCG at the centers of ATAC losses",
      subtitle = "The same 3,782 sites at both ages. Lines connect group means. Vertical scales differ across panels.",
      x = NULL, y = "Measured fraction (%)", colour = NULL) +
  theme_classic(base_size = 11) + theme(legend.position = "bottom")
ggsave(file.path(figures,"development.pdf"), development, width = 10.6, height = 6.4, device = cairo_pdf)
cat("Saved the two figures in", figures, "and their data in", tables, "\n")
