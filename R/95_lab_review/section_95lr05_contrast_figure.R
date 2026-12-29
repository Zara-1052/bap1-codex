# 95_lab_review/section_95lr05_contrast_figure.R
# How much does the DNA contrast change with position and matching rules?
# Unit: a sex and batch comparison in one region group and analysis.
# Inputs: 95lr01 pair effects. Outputs: figures/positions.tsv, means.tsv,
# gaps.tsv and adult_effects.pdf.
# Working directory: research/R
# Rscript 95_lab_review/section_95lr05_contrast_figure.R

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(patchwork)
})
source("shared/precision.R")
out <- "95_lab_review/figures"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
tables <- "95_lab_review/tables"
windows <- read.delim(file.path(tables, "window_pairs.tsv"))
dyads <- read.delim(file.path(tables, "shared_pairs.tsv"))
arms <- c(KR = "#654299", Ac = "#00766A")
groups <- c(KR = "KR · Higher H3K4me3 and RING1B", Ac = "Ac · Lower H3K27ac")
choices <- data.frame(row = 5:1,
    analysis = c("core", "positive", "shared", "common", "full"),
    label = c("Primary 500 bp windows", "Matched H2AK119ub gains",
              "Shared CpGs in two assays", "Common coverage", "Also match mutant chromatin"))

# 1. Keep the assay fixed at evoC. The shared-site row uses two-strand
# means at completely covered positions. The other rows use full windows.
whole <- windows %>% transmute(analysis = ifelse(model == "full", "full", mode), pair, KR, Ac) %>%
    tidyr::pivot_longer(c(KR, Ac), names_to = "arm", values_to = "points")
both <- dyads %>% filter(assay == "T", metric == "mean") %>%
    transmute(analysis = "shared", pair, arm, points = estimate)
positions <- bind_rows(whole, both) %>%
    left_join(choices, by = "analysis", relationship = "many-to-one") %>%
    mutate(y = row + if_else(arm == "KR", .15, -.15),
           pair_y = y + c(-.094, -.031, .031, .094)[match(pair, c("F1", "F2", "M1", "M2"))])
stopifnot(!anyNA(positions), all(table(positions$arm, positions$analysis) == 4L),
          !anyDuplicated(positions[c("analysis", "pair", "arm")]))
print(filter(positions, analysis == "shared"))

# 2. Equal weight for each of the four comparisons. Compare gaps within
# the same analysis. Rows reuse the same animals and are not replications.
means <- positions %>% group_by(analysis, row, arm, y) %>% summarise(points = mean(points), .groups = "drop")
gaps <- means %>% select(analysis, row, arm, points) %>%
    tidyr::pivot_wider(names_from = arm, values_from = points) %>% mutate(gap = KR - Ac)
print(gaps)
write_precise(positions, file.path(out, "positions.tsv"))
write_precise(means, file.path(out, "means.tsv"))
write_precise(gaps, file.path(out, "gaps.tsv"))

# 3. Small symbols show pool contrasts. The number to the right of
# each row is the signed difference between the two group means.
positions <- read.delim(file.path(out, "positions.tsv"))
means <- read.delim(file.path(out, "means.tsv"))
gaps <- read.delim(file.path(out, "gaps.tsv"))
base <- theme_minimal(base_size = 11.5) +
    theme(panel.grid = element_blank(), axis.title.y = element_blank(),
          axis.text = element_text(colour = "#344650"), plot.title = element_text(face = "bold", size = 11))
horizontal <- scale_y_continuous(limits = c(.45, 5.55), breaks = choices$row, labels = choices$label,
                                 expand = c(0, 0))
rows <- geom_hline(yintercept = c(1.5, 2.5, 3.5, 4.5), colour = "#dce5e8", linewidth = .35)
left <- ggplot(positions, aes(points, y, colour = arm)) + rows +
    geom_vline(xintercept = 0, colour = "#687780", linewidth = .4) +
    geom_segment(data = means, aes(x = 0, xend = points, yend = y), linewidth = .65) +
    geom_point(aes(y = pair_y), shape = 1, size = 1.85, stroke = .65) +
    geom_point(data = means, size = 2.8) +
    horizontal + scale_x_continuous(limits = c(-11, 10), breaks = seq(-10, 10, 5), expand = c(0,0)) +
    scale_colour_manual(values = arms, breaks = names(arms), labels = groups, name = NULL) +
    labs(title = "Change in total modified CG", x = "Adult mutant minus control (percentage points)") +
    base + theme(axis.text.y = element_text(size = 10))
numbers <- gaps %>% tidyr::pivot_longer(c(KR, Ac, gap), names_to = "column",
                                             values_to = "value") %>%
    mutate(column = factor(column, levels = c("KR", "Ac", "gap")))
write_precise(numbers, file.path(out, "printed_estimates.tsv"))
right <- ggplot(numbers, aes(column, row, colour = column)) + rows +
    geom_text(aes(label = sprintf("%+.2f", value)), fontface = "bold", size = 3.6, show.legend = FALSE) +
    scale_colour_manual(values = c(arms, gap = "#14354A"), guide = "none") +
    scale_x_discrete(position = "top", labels = c("KR", "Ac", "KR − Ac")) +
    horizontal + labs(x = NULL) + base +
    theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 10.5, face = "bold"))
plot <- (left | right) + plot_layout(widths = c(2.55, 1), guides = "collect") +
    plot_annotation(title = "Matching additional chromatin changes narrows the DNA difference",
        subtitle = "Each open circle is one pair of DNA pools. Solid dots show the four-pair means.",
        caption = "The last two comparisons share an eligibility rule. The same four adult pairs contribute throughout.",
        theme = theme(plot.title = element_text(face = "bold", colour = "#14354A", size = 15.5),
                      plot.subtitle = element_text(size = 10.8),
                      plot.caption = element_text(hjust = 0, colour = "#344650", size = 9.6))) &
    theme(legend.position = "bottom")
ggsave(file.path(out, "adult_effects.pdf"), plot, width = 10, height = 5.65, device = cairo_pdf)
cat("Saved the paired effects, estimates and PDF in", out, "\n")
