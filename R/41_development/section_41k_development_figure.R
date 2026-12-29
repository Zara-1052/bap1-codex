# 41_development/section_41k_development_figure.R
# Does the genotype change have a common direction across the two ages?
# Unit: library points, or a mutant minus control estimate and 95% interval.
# Inputs: 41g–h Frank summaries, 01a and 02a library labels.
# Outputs: 41_development/figures/time_specificity.pdf, tables/figure_*.tsv
# Working directory: research/R
# Rscript 41_development/section_41k_development_figure.R

suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(patchwork)})
source("shared/age_effects.R")
source("shared/precision.R")
tables <- "41_development/tables"
figures <- "41_development/figures"
dir.create(figures, showWarnings = FALSE)
read_frank <- function(name) {
  data.table::fread(file.path(tables, paste0("frank_", name, ".tsv.gz")),
                    data.table = FALSE, na.strings = "NA")
}
genotype <- c(control = "#15616e", mutant = "#b04424")
ages <- c(P12 = "#715080", adult = "#176f83")
zones <- c(core_matched = "#ad5c00", flank_matched = "#486782")
theme_lab <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(size = 12, face = "bold"), plot.margin = margin(8,10,8,8))
offset <- c(control = -.17, mutant = .17)

# 1. Draw all measured libraries. Horizontal offsets merely separate dots
# within a group. Short horizontal segments give the group means.
plot_points <- function(x) {
  x %>% group_by(stage, condition) %>%
    mutate(mid = match(stage,c("P12","adult")) + offset[condition],
           point = mid + seq(-.085,.085,length.out = n()), average = mean(value)) %>% ungroup()
}
library_plot <- function(x, title, label) {
  means <- distinct(x, mid, average, condition)
  ggplot(x, aes(point, value, colour = condition)) +
    geom_hline(yintercept = 0, colour = "grey58", linetype = 2) +
    geom_point(size = 2.7) +
    geom_segment(data = means, aes(x = mid - .12, xend = mid + .12, y = average, yend = average),
                 linewidth = .85) +
    scale_x_continuous(breaks = 1:2, labels = c("P12","Adult"), limits = c(.52,2.48)) +
    scale_colour_manual(values = genotype, labels = c("Control","Mutant")) +
    labs(title = title, x = NULL, y = label) + theme_lab
}
ratios <- read_frank("tracks") %>%
  filter(subset == "AC", window == "near", method == "log2_ratio") %>%
  inner_join(primary_tracks() %>% filter(mark == "ac") %>% select(track,stage,condition),
             by = "track", relationship = "one-to-one") %>%
  mutate(condition = if_else(condition == "mut","mutant","control")) %>% plot_points()
a <- library_plot(ratios, "A   Early sites lead at P12, late sites in adults",
                  "H3K27ac, log₂(late / early)") +
  geom_text(data = distinct(ratios, mid, average, condition, stage),
    aes(x = mid, y = average + if_else(stage == "adult",.55,-.52), label = sprintf("%+.2f",average)),
    show.legend = FALSE, fontface = "bold", size = 3.25) +
  scale_y_continuous(limits = c(-2,3.8))

# 2. The shift reverses with age. Check that the result survives requiring
# continued accessibility or excluding another factor's binding sites.
labels <- c(AC = "All distal", AC_bothDHS = "DHS at both ages", AC_noZic = "No Zic detected",
            AC_noCTCF = "No CTCF peak or motif")
effects <- read_frank("contrasts") %>%
  filter(subset %in% names(labels), mark == "ac", window == "near", method == "log2_ratio") %>%
  mutate(row = match(subset, rev(names(labels))) + if_else(stage == "P12", .135, -.135))
for (age in names(ages)) {
  row <- filter(effects, subset == "AC", stage == age)
  stopifnot(max(abs(ratios$average[ratios$stage == age & ratios$condition == "control"] - row$wt)) < 1e-10,
            max(abs(ratios$average[ratios$stage == age & ratios$condition == "mutant"] - row$mut)) < 1e-10)
}
b <- ggplot(effects, aes(delta, row, colour = stage)) +
  geom_vline(xintercept = 0, colour = "grey58", linetype = 2) +
  geom_segment(aes(x = lo, xend = hi, yend = row), linewidth = .8) + geom_point(size = 2.7) +
  scale_y_continuous(breaks = 1:4, labels = rev(unname(labels)), limits = c(.5,4.5)) +
  scale_colour_manual(values = ages, breaks = c("P12","adult"), labels = c("P12","Adult")) +
  labs(title = "B   H3K27ac separation shrinks at both ages", y = NULL,
       x = "Mutant − control (log₂ ratio)") + theme_lab

# 3. The denominator here is the number of sites with shared CpGs in
# both regions. Label it independently for the early and late groups.
adult <- read_frank("CG") %>% filter(subset == "AC", mark == "hmc", stage == "adult",
                    region %in% names(zones), class %in% c("early","late")) %>%
  mutate(position = match(class,c("early","late")) + if_else(region == "core_matched",-.15,.15))
support <- filter(adult, region == "core_matched") %>% arrange(class)
c_plot <- ggplot(adult, aes(position, delta, colour = region)) +
  geom_hline(yintercept = 0, colour = "grey58", linetype = 2) +
  geom_linerange(aes(ymin = lo, ymax = hi), linewidth = .95) + geom_point(size = 2.8) +
  geom_text(aes(y = hi + .32, label = sprintf("%+.2f", delta)), size = 3.2,
            fontface = "bold", show.legend = FALSE) +
  scale_x_continuous(breaks = 1:2, labels = paste0(c("Early","Late"), " sites\nn = ",
                      format(support$n, big.mark = ",")), limits = c(.5,2.5)) +
  scale_y_continuous(expand = expansion(mult = c(.10,.13))) +
  scale_colour_manual(values = zones, labels = c("Center","Flanks")) +
  labs(title = "C   Adult 5hmCG changes depend on position", x = NULL,
       y = "Mutant − control (percentage points)") + theme_lab

# 4. Subtract early from late in the same pool before drawing it. This
# subtracts the spatial contrasts, rather than the raw center values.
profile <- read_frank("CG_libraries") %>%
  filter(subset == "AC", mark == "hmc", region == "core_minus_flank") %>%
  select(sample, class, value) %>%
  tidyr::pivot_wider(names_from = class, values_from = value) %>% mutate(value = late - early) %>%
  inner_join(dna_pools(), by = c("sample" = "sample_id"), relationship = "one-to-one") %>% plot_points()
stopifnot(all(table(profile$stage, profile$condition) == 4))
d <- library_plot(profile, "D   Spatial 5hmCG differs between age groups",
                  "Late − early for center − flank\n(percentage points)")
for (name in c("ratios","effects","adult","profile"))
  write_precise(get(name), file.path(tables,paste0("figure_",name,".tsv")))

combined <- (a | b) / (c_plot | d) + plot_annotation(
  title = "Bap1 loss reduces the contrast between early and late regulatory sites",
  subtitle = sprintf("Normal P7 and P60 H3K27ac calls define %s early and %s late distal sites. The points show Ferguson Lab measurements.",
                     format(ratios$n_early[1],big.mark=","), format(ratios$n_late[1],big.mark=",")),
  caption = paste("A and D show libraries with group means. B and C show 95% model intervals.",
                  "H3K27ac spans ±500 bp. DNA centers span ±200 bp and flanks span 501–2,000 bp.",
                  "Frank et al. · GSE60731", sep = "\n"),
  theme = theme(plot.title = element_text(face = "bold", size = 16),
                plot.caption = element_text(hjust = 0, colour = "#354655"),
                plot.margin = margin(18,18,12,18)))
ggsave(file.path(figures,"time_specificity.pdf"), combined, width = 11.4, height = 8.8,
       device = cairo_pdf)
cat("Saved", file.path(figures,"time_specificity.pdf"), "\n")
