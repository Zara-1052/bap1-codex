# 36_architecture/section_36n1_matched_figure.R
# Do matched compartment and modification differences develop together?
# Unit  a cohort mean across the same primary pairs or one lab library
# Inputs  36c1 reference, 36h2 sample contrasts and interactions
# Outputs  36_architecture/figures/matched.pdf and tables/matched_{reference,
#          plot_points,plot_means,plot_intervals}.tsv
# Working directory  research/R. Rscript 36_architecture/section_36n1_matched_figure.R

suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
source("34_regional/figure_values.R")
source("36_architecture/measurement_tables.R")
setDTthreads(1L)
out <- "36_architecture/tables"
figures <- "36_architecture/figures"
dir.create(figures, showWarnings = FALSE)
atlas <- after_export(readRDS(file.path(out,"reference.rds")))
study <- readRDS(file.path(out, "matched.rds"))
matched <- study$pairs[form == "mid"]
samples <- after_export(study$samples)[match == "mid" & mode == "value"]
effects <- after_export(study$effects)[match == "mid" & mode == "value" & contrast == "interaction"]
ages <- list(B = c(0L,3L,7L,10L,14L,17L,21L,28L,56L,175L,385L,637L), F = c(0L,14L,21L,56L))
assays <- c("pc","u10_near","hmc","mc","total")
titles <- c("B   Compartment PC1","C   Long cis preference","D   5hmCG","E   5mCG","F   Classified CG sum")
colours <- c(Control = green, Mutant = rust)
panel_theme <- axis_theme + theme(panel.grid.major.y = element_line(colour = "#e4ebef", linewidth = .32))

# 36n1.1  Reconstruct the selected healthy age series ----------------------
# The original age panel displays B385 and B637. B365 contributes to the
# separate pooled old group in 36c1. The horizontal scale expands early days.
records <- list()
for (group in names(ages)) for (day in ages[[group]]) {
    value <- atlas[[paste0("raw_", group, day)]]
    gain <- value[match(matched$gain_idx, atlas$idx)]
    loss <- value[match(matched$loss_idx, atlas$idx)]
    records[[length(records)+1L]] <- data.table(cohort = group, day, delta = mean(gain, na.rm = TRUE) - mean(loss, na.rm = TRUE),
        log_day = log2(day + 2), n_gain = sum(is.finite(gain)), n_loss = sum(is.finite(loss)))
}
series <- rbindlist(records)
print(series[day %in% c(14,56)])
ticks <- c(0,7,14,28,56,175,637)
reference <- ggplot(series, aes(log_day, delta, colour = cohort, shape = cohort)) +
    geom_hline(yintercept = 0, linetype = "dotted", colour = text_alt) +
    geom_line(linewidth = .8) + geom_point(size = 2.5) +
    scale_x_continuous(breaks = log2(ticks + 2), labels = ticks) +
    scale_colour_manual(values = c(B = purple, F = text_alt), labels = c("C57BL/6J","F1 hybrid")) +
    scale_shape_manual(values = c(16,17), labels = c("C57BL/6J","F1 hybrid")) +
    labs(title = "A   Healthy granule cells", subtitle = "P56 minus P14 defined the two region groups",
         x = "Postnatal day, log₂(day + 2)", y = "Partner CpGs per million") + panel_theme

# 36n1.2  Retain the unpaired sample points and their group means ---------
# Each library is gain minus loss over the same locations. A horizontal
# offset distinguishes replicate points. Lines link the group means only.
points <- samples[assay %in% assays]
points[, group := column %/% (.N %/% 4L), by = assay]
points[, `:=`(genotype = ifelse(group %% 2L == 0,"Control","Mutant"),
             age = ifelse(group >= 2L,"Adult",ifelse(assay %in% assays[1:2],"P13","P12")))]
points[, center := group %/% 2L + (group %% 2L - .5) * .14]
points[, x := center + seq(-.05, .05, length.out = .N), by = .(assay,group)]
averages <- points[, .(y = mean(diff), n = .N), by = .(assay,age,genotype,center)]
intervals <- effects[assay %in% assays, .(assay,estimate,lo,hi)]
intervals[, label := sprintf("Interaction  %+.3f  [%+.3f, %+.3f]", estimate,lo,hi)]
print(intervals)
write_precise(series,file.path(out,"matched_reference.tsv"))
write_precise(points,file.path(out,"matched_plot_points.tsv"))
write_precise(averages,file.path(out,"matched_plot_means.tsv"))
write_precise(intervals,file.path(out,"matched_plot_intervals.tsv"))

# 36n1.3  Compare the two PC1 ages before looking at DNA ------------------
lab_panel <- function(k) {
    field <- assays[k]
    values <- points[assay == field]
    center <- averages[assay == field]
    ticks <- if (k < 3L) c("P13","Adult") else c("P12","Adult")
    unit <- c("PC1 units","log₂ (≥10 Mb / 1–9 Mb)", rep("Percentage points",3))[k]
    p <- ggplot(values, aes(x, diff, colour = genotype))
    if (min(values$diff) < 0 && max(values$diff) > 0) p <- p + geom_hline(yintercept = 0, linetype = "dotted",colour = text_alt)
    p + geom_line(data = center, aes(center, y, colour = genotype), inherit.aes = FALSE, linewidth = .8) +
        geom_point(size = 3, shape = 21, aes(fill = genotype), colour = "white", stroke = .55) +
        scale_x_continuous(breaks = 0:1, labels = ticks, limits = c(-.22,1.22)) +
        scale_colour_manual(values = colours) + scale_fill_manual(values = colours) +
        labs(title = titles[k], subtitle = intervals[assay == field, label], x = NULL, y = unit) + panel_theme
}
pc1 <- lab_panel(1L)
panels <- c(list(reference,pc1), lapply(2:5,lab_panel))
page <- wrap_plots(panels, ncol = 3, guides = "collect") +
    plot_annotation(title = "Compartment separation develops in both genotypes",
       subtitle = sprintf("Each panel subtracts normal losses from gains across %d pairs of 1 Mb windows selected in healthy granule cells.",nrow(matched)),
       caption = paste("Points in B–F show bulk libraries, with three Hi-C or four evoC observations per group. Lines join group means.",
          "The interaction is the adult minus early change in the mutant–control difference. Brackets show 95% library intervals.",sep = "\n"),
       theme = page_theme) & theme(legend.position = "bottom")
ggsave(file.path(figures,"matched.pdf"), page, width = 14.1, height = 8.4, device = cairo_pdf, bg = "white")
cat("Saved",file.path(figures,"matched.pdf"),"and its four plotting tables\n")
