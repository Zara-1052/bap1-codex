# 37_nuclear/section_37v_history_figure.R
# What separates two normal activation rankings when age and reference tissue differ?
# Unit  one external site, one normal accessibility profile or a weighted Bap1 contrast
# Inputs  37r1 scores, 37s2 balance and effects, 37t2 held-out contrasts
# Outputs  37_nuclear/figures/history.pdf and tables/history_{figure,hexagons,access_plot,split_plot}.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37v_history_figure.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("shared/precision.R")
source("shared/decimal_input.R")
source("37_nuclear/hexagons.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
figures <- "37_nuclear/figures"
dir.create(figures, showWarnings = FALSE)
read_plotted <- function(name) as.data.table(tsv_decimal(file.path(out, paste0(name, "_10g.tsv.gz"))))
sites <- read_plotted("normal_lineage_scores")
balance <- read_plotted("history_balances")
effects <- read_plotted("history_matched")
held <- read_plotted("temporal_split_effects")
colors <- c(Frank = "#6b4591", Zhao = "#087e73")
style <- theme_classic(base_size = 11) + theme(plot.title = element_text(size = 12, face = "bold"))

# 37v.1  Count the sites in the original 65 by 43 hexagonal grid -----------
# Only the color scale is logged. The axes are independent log2 ratios.
hex <- history_hexagons(sites)
rho <- cor(sites$Zhao, sites$Frank, method = "spearman")
write_precise(hex$counts, file.path(out, "history_hexagons.tsv"))
saveRDS(hex, file.path(out, "history_hexagons.rds"))
density <- ggplot(hex$vertices, aes(x, y, group = cell, fill = count)) +
    geom_polygon(linewidth = 0, colour = NA) +
    geom_vline(xintercept = 0, colour = "grey45", linewidth = .32) +
    geom_hline(yintercept = 0, colour = "grey45", linewidth = .32) +
    scale_fill_gradient(low = "#d5e8f6", high = "#06457a", transform = "log10") +
    labs(title = "A   Normal activation rankings", subtitle = sprintf("Spearman correlation %.3f", rho),
         x = "P20 vs P10, log2 ratio", y = "P60 vs P7, log2 ratio", fill = "Sites per\nhexagon") + style

# 37v.2  Keep the two sexes as distinct atlas measurements ----------------
states <- c("P07_prog", "P07_diff", "P07_mature", "P14_diff", "P14_mature", "P63_mature")
access <- balance[model == "raw" & grepl("^P[0-9]+_[FM]_", mark)]
access[, state := sub("_[FM]_", "_", mark)]
access <- access[state %in% states]
access[, sex := sub("^P[0-9]+_([FM])_.*", "\\1", mark)]
access[, x := match(state, states) + fifelse(target == "Frank", -.12, .12) + fifelse(sex == "F", -.04, .04)]
stopifnot(nrow(access) == 24L)
write_precise(access, file.path(out, "history_access_plot.tsv"))
profiles <- ggplot(access, aes(x, log_ratio, colour = target, shape = sex)) +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
    geom_point(size = 2.6) +
    scale_x_continuous(breaks = 1:6, labels = c("P7\nprecursor", "P7\ndiff.", "P7\nmature",
                                               "P14\ndiff.", "P14\nmature", "P63\nmature")) +
    scale_shape_manual(values = c(F = 16, M = 15), labels = c("Female", "Male")) +
    scale_colour_manual(values = colors) +
    coord_cartesian(ylim = c(-1.22, .89)) +
    labs(title = "B   Normal accessibility", x = "Reference age and cell state",
         y = "Granule accessibility, log2(higher / lower)", colour = NULL, shape = NULL) + style +
    theme(legend.position = "bottom")

# 37v.3  Plot fitted limits and then the four individual withheld splits ---
# The split estimates overlap. Plot their values and mean only, without
# treating the four estimates as independent biological observations.
models <- c("raw", "sequence", "all_measured")
chosen <- effects[stage == "adult" & model %in% models &
                  ((mark == "ac" & method == "ratio") | (mark == "core_sum" & method == "mean"))]
chosen[, x := match(model, models) + fifelse(target == "Frank", -.14, .14)]
splits <- held[model == "study_both" & stage == "adult" &
               ((mark == "ac" & method == "ratio") | (mark == "core_sum" & method == "mean"))]
splits[, at := 4 + fifelse(target == "Frank", -.15, .15)]
splits[, x := at + seq(-.083, .083, length.out = .N), by = .(target, mark)]
splits[, average := mean(delta), by = .(target, mark)]
stopifnot(nrow(chosen) == 12L, nrow(splits) == 16L)
write_precise(splits, file.path(out, "history_split_plot.tsv"))
limits <- chosen[, .(target, mark, model, n_high, n_low, ess1 = ess_high, ess0 = ess_low, delta, lo, hi)]
ranges <- splits[, .(ess1 = min(ess_high), ess0 = min(ess_low), delta = mean(delta),
                     min_split = min(delta), max_split = max(delta)), by = .(target, mark, model)]
report <- rbind(limits, ranges, fill = TRUE)
write_precise(report, file.path(out, "history_figure.tsv"))
print(report)
history_plot <- function(endpoint, title, axis) {
    x <- chosen[mark == endpoint]
    r <- splits[mark == endpoint]
    ggplot(x, aes(x, delta, colour = target)) +
        geom_hline(yintercept = 0, linetype = "dashed", colour = "grey55") +
        geom_errorbar(aes(ymin = lo, ymax = hi), width = .09, linewidth = .7) +
        geom_point(size = 2.8) +
        geom_segment(data = unique(r, by = "target"),
                     aes(x = at - .113, xend = at + .113, y = average, yend = average), linewidth = .65) +
        geom_point(data = r, size = 1.9) +
        scale_colour_manual(values = colors, guide = "none") +
        scale_x_continuous(breaks = 1:4, labels = c("Other\nhistory", "+ strength\nand sequence",
                                                  "+ independent\ncell profiles", "+ lab control\nsplits")) +
        coord_cartesian(xlim = c(.52, 4.46)) +
        labs(title = title, x = NULL, y = axis) + style
}
ac <- history_plot("ac", "C   Adult H3K27ac", "Genotype effect on log2 ratio")
dna <- history_plot("core_sum", "D   Adult center 5mCG + 5hmCG", "Genotype effect (percentage points)")
plot <- ((density | profiles) / (ac | dna)) + plot_annotation(
    title = "Two normal activation histories distinguish different Bap1 responses",
    subtitle = sprintf("%s eligible distal sites. Frank compares whole cerebellum at P60 vs P7. Zhao compares a labeled granule lineage at P20 vs P10.",
                       format(nrow(sites), big.mark = ",")),
    caption = paste("B–D compare higher and lower change within P14 and opposite-history strata.",
       "C and D show mutant minus control with 95% library intervals. Final points are four overlapping control splits.",
       sep = "\n"))
ggsave(file.path(figures, "history.pdf"), plot, width = 12.5, height = 8.6, device = cairo_pdf)
cat("Saved normal history, atlas and adult response panels in", figures, "\n")
