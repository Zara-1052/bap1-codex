# 96_gene_development/section_96gd03_age_figure.R
# Which local positions account for the excess adult 5mCG?
# Unit: a DNA pool, an age-specific cohort mean or a genotype-by-age effect.
# Inputs: 96gd02 levels and model estimates.
# Outputs: figures/age_effects.pdf and the three plot tables in figures/.
# Working directory: research/R
# Rscript 96_gene_development/section_96gd03_age_figure.R

suppressPackageStartupMessages({
    library(dplyr)
    library(ggplot2)
    library(patchwork)
})
source("shared/precision.R")
out <- "96_gene_development/figures"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
tables <- "96_gene_development/tables"
pools <- read.delim(file.path(tables,"pool_levels.tsv"))
levels_by_group <- read.delim(file.path(tables,"mean_levels.tsv"))
models <- read.delim(file.path(tables,"genotype_changes.tsv"))
labels <- c(low = "Low local H3K27ac", high = "High local H3K27ac")
forms <- c(M = "5mCG", H = "5hmCG", T = "Total modified CG", F = "5hmCG share")
colors <- c(control = "#136E77", mutant = "#AE4B29")
# These denominators must follow an edit to either rank cutoff in 96gd01.
sizes <- distinct(pools,genes,bins)
if (nrow(sizes)!=1L) {print(sizes);stop("Check that all pools use the same two tails")}
gene_count <- format(sizes$genes,big.mark=",",trim=TRUE)
positions_per_tail <- format(sizes$bins,big.mark=",",trim=TRUE)

# 1. Plot the four observations per cohort beside the age means.
# Position offsets expose coincident pools. The two ages sample different
# animals. Only cohort means are joined over age.
at_group <- function(x) ifelse(x$stage == "P12", 1, 2) + ifelse(x$condition == "control", -.055, .055)
points <- pools %>% select(side, stage, condition, sample_id, sex, batch, offset, M) %>%
    mutate(x = at_group(.) + ((offset %% 4L) - 1.5) * .020)
means <- levels_by_group %>% filter(mark == "M") %>%
    mutate(x = at_group(.), hjust = if_else(condition == "control", 1, 0),
           label_x = x + if_else(condition == "control", -.135, .135),
           label = sprintf("%.2f", mean_pct))
changes <- models %>% filter(mark %in% names(forms), term == "interaction") %>%
    mutate(y = 5 - match(mark, names(forms)), label = sprintf("%+.2f", points))
write_precise(points,file.path(out,"individual_pools.tsv"))
write_precise(means,file.path(out,"age_means.tsv"))
write_precise(changes,file.path(out,"interaction_limits.tsv"))

# 2. Show the two local groups on the same percentage scale. F measures a
# share within the classified pool. T includes untyped modified calls.
points <- read.delim(file.path(out, "individual_pools.tsv"))
means <- read.delim(file.path(out, "age_means.tsv"), colClasses = c(label = "character"))
changes <- read.delim(file.path(out, "interaction_limits.tsv"), colClasses = c(label = "character"))
# Preserve the original scales when possible and expand them if a new
# choice of tails places an observation or confidence limit outside.
age_span <- range(28,82,points$M,means$mean_pct)
effect_span <- range(-6.1,9.65,changes$lo,changes$hi)
points$side <- factor(points$side, levels = names(labels))
means$side <- factor(means$side, levels = names(labels))
changes$side <- factor(changes$side, levels = names(labels))
columns <- facet_wrap(~side, nrow = 1, labeller = as_labeller(labels))
base <- theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 11.5), panel.spacing.x = grid::unit(2,"lines"),
    plot.title = element_text(face = "bold", size = 11.5), legend.position = "top")
age <- ggplot(means, aes(x, mean_pct, colour = condition)) +
    geom_line(aes(group = condition), linewidth = .85) +
    geom_point(data = points, aes(y = M), size = 2, shape = 1, stroke = .65) +
    geom_point(size = 2.7) +
    geom_text(aes(x = label_x, label = label, hjust = hjust), size = 3.6, show.legend = FALSE) +
    columns + base + scale_colour_manual(values = colors, breaks = names(colors),
          labels = c("Control", "Bap1 mutant"), name = NULL) +
    scale_x_continuous(breaks = 1:2, labels = c("P12", "Adult"), limits = c(.56, 2.44)) +
    scale_y_continuous(breaks = seq(30,80,10), limits = age_span) +
    labs(x = NULL, y = "5mCG (% of measured CGs)", title = "A    5mCG by age and genotype",
         subtitle = "Open symbols show individual pools. Lines connect the cohort means.")
contrast <- ggplot(changes, aes(points, y)) +
    geom_vline(xintercept = 0, colour = "#617680", linetype = 2) +
    geom_segment(aes(x = lo, xend = hi, yend = y), colour = "#24465C", linewidth = 1) +
    geom_point(colour = "#24465C", size = 2.55) +
    geom_text(aes(x = 9.45, label = label), hjust = 1, size = 3.6, colour = "#14364C") +
    columns + base + theme(panel.grid.major.y = element_blank()) +
    scale_x_continuous(limits = effect_span, breaks = seq(-6,6,3)) +
    scale_y_continuous(breaks = 4:1, labels = unname(forms), limits = c(.5,4.5)) +
    labs(x = "Adult minus P12 change in the genotype difference (percentage points)", y = NULL,
         title = "B    Change in the genotype difference with age",
         subtitle = "A positive estimate means the mutant minus control difference grew with age.")
plot <- age / contrast + plot_layout(heights = c(1.35,1)) +
    plot_annotation(title = sprintf("Developmental changes within the %s genes highest in normal H3K27ac", gene_count),
        subtitle = sprintf("The same %s intervals per tail are measured at both ages. Each gene contributes equally.",
                           positions_per_tail),
        caption = paste("Nominal 95% intervals across pools. The 5hmCG share uses only typed modifications.",
                        "P12 and adult differ in animals and processing. These measurements cannot identify reaction rates.",
                        sep = "\n"),
        theme = theme(plot.title = element_text(face = "bold", colour = "#17384F", size = 15),
                      plot.caption = element_text(hjust = 0, size = 9.7)))
ggsave(file.path(out, "age_effects.pdf"), plot, width = 10, height = 8.4, device = cairo_pdf)
cat("Saved the pool-level figure and plotted tables in", out, "\n")
