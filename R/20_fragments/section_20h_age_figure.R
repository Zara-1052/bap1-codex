# 20_fragments/section_20h_age_figure.R
# Does the adult response agree across definitions of normal maturation?
# Unit: individual H3K27ac preparations and age-specific genotype contrasts.
# Inputs: library ratios and fitted contrasts from 20e and 20g.
# Outputs: tables/ac_age_points.tsv, ac_age_plot.tsv and figures/age_fragments.
# Working directory: research/R
# Rscript 20_fragments/section_20h_age_figure.R

library(data.table)
library(ggplot2)
library(patchwork)
setDTthreads(1L)
out <- Sys.getenv("BAP1_FRAGMENT_OUTPUT","20_fragments/tables")
fig <- Sys.getenv("BAP1_FRAGMENT_FIGURES","20_fragments/figures")
dir.create(fig, recursive = TRUE, showWarnings = FALSE)
ages <- c(H3K27acEarly = "P12", H3K27acLate = "Adult")
markers <- data.table(numerator = c("FrankLate","FrankLateBoth","GC_mature_P14","GC_mature_P63"),
                      denominator = c("FrankEarly","FrankEarlyBoth","GC_mature_P4P7","GC_mature_P14"),
                      name = c("P60 vs P7 peaks","Same, open both ages","Mature P14 vs P4–7","Mature P63 vs P14"))
rankings <- data.table(panel = c("frank","frank","lineage","lineage"),
                       model = c("detection",rep("quintiles",3)),
                       reference = c("original","Frank","Frank","Zhao"),
                       name = c("By peak calls","By signal ratio","Whole cerebellum","Labeled granule cells"))

# 20h.1  Keep the between-preparation variation visible ----
# Center every library against the same age's control mean. Horizontal
# displacements separate points and carry no measurement information.
points <- intervals <- list()
for (tag in names(ages)) {
  x <- fread(file.path(out,paste0(tag,"_ratios.tsv.gz")))
  y <- fread(file.path(out,paste0(tag,"_effects.tsv")))
  v <- merge(x[method == "unique" & metric == "core_ratio"], markers, by = c("numerator","denominator"))
  z <- merge(y[method == "unique" & metric == "core_ratio" & adjust == "collection"],
             markers, by = c("numerator","denominator"))
  v[, collection_id := as.integer(factor(collection))]
  v[, centered := value - mean(value[gt == "ctrl"]), by = name]
  v[, stage := ages[tag]]
  z[, stage := ages[tag]]
  check <- merge(v[gt == "mut", .(observed = mean(centered)), by = name], z, by = "name")
  stopifnot(nrow(check) == nrow(markers), max(abs(check$observed - check$delta)) < 1e-10)
  points[[tag]] <- v
  intervals[[tag]] <- z
}
ac_points <- rbindlist(points)
history <- fread(file.path(out, "history_frag.tsv.gz"))
extra <- merge(history[width == 500L & method == "unique" & chrom_split == -1 & assay %in% names(ages)],
               rankings, by = c("panel","model","reference"))
extra[, stage := ages[assay]]
columns <- c("name","stage","delta","lo","hi","se","df","n_perm","p_perm")
ac_effects <- rbind(rbindlist(intervals)[, ..columns], extra[, ..columns])
stopifnot(!anyDuplicated(ac_effects, by = c("name","stage")), nrow(ac_effects) == 16L)
print(ac_effects)
fwrite(ac_points, file.path(out, "ac_age_points.tsv"), sep = "\t")
fwrite(ac_effects, file.path(out, "ac_age_plot.tsv"), sep = "\t")

# 20h.2  Contrast the reference peak calls with mature-cell atlas markers ----
# The top panels use different vertical ranges to show individual preparations.
# Both lower panels use one scale for the genotype effect and its t interval.
# The old upper axis limit was .58. The P12 peak-call interval reaches .623.
# Use a common .68 limit here so the full interval remains visible.
age_colours <- c(P12 = "#176f90", Adult = "#96465f")
prepared <- copy(ac_points)
prepared[, stage := factor(stage, levels = unname(ages))]
setorder(prepared, name, stage, gt, collection_id, sample)
prepared[, x := as.integer(factor(gt, levels = c("ctrl","mut"))) + seq(-.19,.19,length.out = .N),
         by = .(stage, name, gt)]
prepared[, mean_y := mean(centered), by = .(stage, name, gt)]
prepared[, group_x := ifelse(gt == "ctrl", 1, 2)]
points_panel <- function(label) {
  data <- prepared[name == label]
  means <- unique(data[, .(stage, group_x, mean_y)])
  estimates <- ac_effects[name == label]
  titles <- setNames(sprintf("%s   Δ %+.2f", estimates$stage, estimates$delta), estimates$stage)
  ggplot(data, aes(x, centered, colour = stage)) +
    geom_hline(yintercept = 0, linetype = 3, colour = "grey55") +
    geom_segment(data = means, aes(x = group_x - .28, xend = group_x + .28,
                                    y = mean_y, yend = mean_y, colour = stage),
                 inherit.aes = FALSE, linewidth = 1.0) +
    geom_point(aes(shape = factor(collection_id)), size = 2.7) +
    facet_wrap(~stage, nrow = 1L, labeller = labeller(stage = as_labeller(titles))) +
    scale_x_continuous(breaks = c(1,2), labels = c("Control","Mutant"), limits = c(.48,2.52)) +
    scale_colour_manual(values = age_colours, guide = "none") +
    scale_shape_manual(values = c(16,17,15), guide = "none") +
    labs(title = label, x = NULL, y = "Log₂ ratio relative to control mean") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
}
interval_panel <- function(labels, title) {
  data <- ac_effects[name %in% labels]
  data[, stage := factor(stage, levels = unname(ages))]
  data[, name := factor(name, levels = rev(labels))]
  ggplot(data, aes(delta, name, colour = stage, group = stage)) +
    geom_vline(xintercept = 0, linetype = 3, colour = "grey45") +
    geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(width = .48), linewidth = .55) +
    scale_colour_manual(values = age_colours, name = NULL) +
    scale_x_continuous(breaks = seq(-.6, .6, .3), limits = c(-.75,.68)) +
    labs(title = title, y = NULL, x = "Mutant − control in log₂ ratio") +
    theme_minimal(base_size = 11) +
    theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"))
}

p <- (points_panel(markers$name[1]) + points_panel(markers$name[4])) /
     (interval_panel(markers$name, "Developmental stage") +
        interval_panel(rankings$name, "Choice of normal reference")) +
     plot_layout(guides = "collect", heights = c(1,1.1)) +
     plot_annotation(title = "The adult H3K27ac shift depends on the developmental comparison",
                     subtitle = "Unique fragment midpoints within 500 bp of each center",
                     caption = paste("Each point above is one preparation. Shapes denote collections within age and bars show genotype means.",
                                     "Below, 95% intervals adjust for collection. P12 has four preparations per genotype and adults have five.",
                                     "Peak calls and signal ratios use the P14 DNase panel. Both tissue references use the same atlas sites.",
                                     sep = "\n"),
                     tag_levels = "A",
                     theme = theme(plot.title = element_text(face = "bold", size = 16),
                                   plot.caption = element_text(hjust = 0, size = 10)))
p <- p & theme(legend.position = "bottom")
ggsave(file.path(fig,"age_fragments.pdf"), p, width = 11.8, height = 8.5, device = cairo_pdf)
ggsave(file.path(fig,"age_fragments.png"), p, width = 11.8, height = 8.5, dpi = 165)
cat("Saved point and estimate tables in", out, "and age_fragments.pdf and .png in", fig, "\n")

# 20h.3  Preserve the earlier axis as a separate illustration ----
# The historical plot clipped the upper interval on its first row. This
# demonstration keeps the original axis and uses the same fitted estimates.
historical <- interval_panel(rankings$name, "Historical panel D with the original axis") +
  coord_cartesian(xlim = c(-.75,.58),expand = FALSE) +
  labs(subtitle = "P12 peak calls reach +0.623, beyond the +0.58 limit")
dir.create(file.path(fig,"historical"),showWarnings=FALSE)
ggsave(file.path(fig,"historical/peak_axis.pdf"),historical,width=7.7,height=4.8,device=cairo_pdf)
