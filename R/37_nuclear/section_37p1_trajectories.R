# 37_nuclear/section_37p1_trajectories.R
# Which absolute DNA levels underlie the later-minus-earlier contrast?
# Unit  one of four evoC pools per genotype and cohort
# Inputs  37m2 lineage library means and 37m3 effects
# Outputs  37_nuclear/figures/core_trajectories.pdf and tables/trajectory_plot.tsv
# Working directory  research/R. Rscript 37_nuclear/section_37p1_trajectories.R

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
source("shared/precision.R")
setDTthreads(1L)
out <- "37_nuclear/tables"
figures <- "37_nuclear/figures"
dir.create(figures, showWarnings = FALSE)
libraries <- fread(file.path(out, "lineage_timing_libraries.tsv.gz"))
tests <- fread(file.path(out, "timing_absolute.tsv"))[panel == "lineage"]
colors <- c(control = "#18608a", mutant = "#b7462f")
mark_labels <- c(core_sum = "5mCG + 5hmCG", core_mc = "5mCG", core_hmc = "5hmCG")
axis_max <- c(core_sum = 56, core_mc = 45, core_hmc = 23)

# 37p1.1  Show every pool at the absolute percentage it contributed ---------
# Genotype offsets separate symbols. The lines join group means from
# distinct cohorts. No mouse or pool contributes at both ages.
means <- libraries[regime == "ctrl8_0.15" & score == "timing" & stratified_by == "ctrl8" &
                   method == "mean" & mark %in% names(mark_labels)]
points <- rbind(means[, .(track, mark, stage, condition, history = "earlier", n = n_low, value = avg_low)],
                means[, .(track, mark, stage, condition, history = "later", n = n_high, value = avg_high)])
points[, at := as.numeric(stage == "adult") + .095 * (2 * (condition == "mutant") - 1)]
points[, x := at + seq(-.076, .076, length.out = .N), by = .(history, mark, stage, condition)]
points[, average := mean(value), by = .(history, mark, stage, condition)]
stopifnot(all(points[, .N, by = .(history, mark, stage, condition)]$N == 4L))
print(points[mark == "core_sum" & stage == "adult", .(history, condition, track, value)])
write_precise(points, file.path(out, "trajectory_plot.tsv"))

# 37p1.2  Link the plotted means to the model's age differences ------------
one_trajectory <- function(field, group) {
    d <- points[history == group & mark == field]
    z <- unique(d, by = c("stage", "condition"))
    inference <- tests[history == group & metric == field]
    for (gt in c("control", "mutant")) {
        change <- z[condition == gt & stage == "adult", average] - z[condition == gt & stage == "P12", average]
        stopifnot(abs(change - inference[contrast == paste0(gt, "_dev"), delta]) < 1e-9)
    }
    interaction <- inference[contrast == "adult_minus_P12"]
    label <- sprintf("Interaction %+.2f  [%+.2f, %+.2f] pp", interaction$delta, interaction$lo, interaction$hi)
    ggplot(d, aes(x, value, colour = condition)) +
        geom_line(data = z, aes(x = at, y = average, group = condition), linewidth = .65) +
        geom_segment(data = z, aes(x = at - .103, xend = at + .103, y = average, yend = average), linewidth = .75) +
        geom_point(size = 1.9) +
        scale_colour_manual(values = colors, breaks = c("control", "mutant"), labels = c("Control", "Mutant")) +
        scale_x_continuous(breaks = 0:1, labels = c("P12", "Adult")) +
        coord_cartesian(xlim = c(-.24, 1.24), ylim = c(0, axis_max[field])) +
        labs(title = mark_labels[field], subtitle = label, y = if (field == "core_sum") "Central modified CG (%)" else NULL,
             x = NULL, colour = NULL) +
        theme_classic(base_size = 11) + theme(plot.subtitle = element_text(size = 9))
}
row <- function(group) {
    p <- lapply(names(mark_labels), one_trajectory, group = group)
    title <- paste(if (group == "earlier") "Earlier-active" else "Later-active",
                   "sites", format(unique(points[history == group, n]), big.mark = ","))
    panels <- wrap_plots(p, nrow = 1L, guides = "collect") & theme(legend.position = "right")
    row_title <- plot_annotation(title = title, theme = theme(plot.title = element_text(face = "bold", size = 13)))
    wrap_elements(full = panels + row_title)
}
plot <- (row("earlier") / row("later")) +
    plot_annotation(caption = paste("Each point is one pool of three mice. The lines join means of separate cohorts.",
                   "The interaction compares mutant minus control changes with age, with 95% limits in percentage points.",
                   sep = "\n"))
ggsave(file.path(figures, "core_trajectories.pdf"), plot, width = 12, height = 7.7)
cat("Saved six absolute trajectory panels in", figures, "\n")
