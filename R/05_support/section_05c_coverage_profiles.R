# 05_support/section_05c_coverage_profiles.R
# Where does coverage disappear and how often are whole features affected?
# Unit: library within a 15 kb bin, or one gene / one full peak.
# Inputs: 05a interval records, 05b locus definitions, 01b/c/e measurements.
# Outputs: 05_support/tables/{locus_plot,coverage_means,incomplete_genes}.tsv.gz,
# interval_scope.tsv and figures/patches.pdf
# Working directory: research/R
# Rscript 05_support/section_05c_coverage_profiles.R

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
})
source("shared/measurements.R")
tables <- "05_support/tables"
figures <- "05_support/figures"
dir.create(figures, showWarnings = FALSE, recursive = TRUE)
focus <- read.delim(file.path(tables, "focus.tsv"))
loci <- c("Rims1", "Auts2")
width <- 15000L
flank <- 250000L

# 1. Weight each measured CpG equally at high and low depth. Keep the
# underlying numerator and denominator, including bins without CpGs.
locus_bins <- function(gene) {
  span <- focus[focus$name == gene & focus$section == "patch", ][1, ]
  chrom <- span$chrom
  edges <- seq(span$start - flank, span$end + flank + width - 1L, by = width)
  pilot <- readRDS(file.path("01_measurements/wgbs", paste0(chrom, ".rds")))
  pos <- pilot$pos
  n <- diff(findInterval(edges, pos, left.open = TRUE))
  at_age <- lapply(c("P12", "adult", "pilot"), function(stage) {
    if (stage == "pilot") {
      depth <- pilot$counts[, , "m"] + pilot$counts[, , "u"]
    } else {
      counts <- read_counts(stage, chrom)
      depth <- counts[, , "num_modC"] + counts[, , "num_C"]
    }
    bind_rows(lapply(colnames(depth), function(id) {
      measured <- pos[depth[, id] > 0]
      observed <- diff(findInterval(edges, measured, left.open = TRUE))
      stopifnot(all(observed <= n))
      data.frame(gene, chrom, stage, sample = id, start = head(edges, -1), end = tail(edges, -1),
                 ref = n, observed, pct = ifelse(n > 0, 100 * observed / n, NA_real_))
    }))
  })
  bind_rows(at_age)
}
rims1 <- locus_bins("Rims1")
print(head(rims1))
profile <- bind_rows(rims1, locus_bins("Auts2"))
means <- profile %>% group_by(gene, chrom, stage, start, end, ref) %>%
  summarise(pct = mean(pct), .groups = "drop")
print(means %>% filter(ref == 0) %>% count(gene, stage))
data.table::fwrite(profile, file.path(tables, "locus_plot.tsv.gz"), sep = "\t", na = "NA")
data.table::fwrite(means, file.path(tables, "coverage_means.tsv.gz"), sep = "\t", na = "NA")

# 2. All four pilot mice contributed to adult pools. This comparison
# measures assay coverage. It cannot identify the missing 5hmCG level.
plot_labels <- c(P12 = "P12 evoC", adult = "Adult evoC", pilot = "Adult WGBS")
colors <- c(P12 = "#5250A1", adult = "#007362", pilot = "#B14C24")
for_plot <- function(x) x %>%
  mutate(assay = factor(if_else(stage == "pilot", "WGBS", "evoC"), levels = c("evoC", "WGBS")),
         mb = (start + end) / 2e6, gene = factor(gene, levels = loci))
spans <- focus %>% filter(section == "patch", name %in% loci) %>%
  transmute(gene = factor(name, levels = loci), left = start / 1e6, right = end / 1e6)
genes <- focus %>% filter(section == "gene", name %in% loci) %>%
  transmute(gene = factor(name, levels = loci), start = start / 1e6, end = end / 1e6,
            assay = factor("evoC", levels = c("evoC","WGBS")),
            label = paste(adult_calls, "adult calls over", format(nref, big.mark = ","), "CpGs"))
p <- ggplot() +
  geom_rect(data = spans, aes(xmin = left, xmax = right, ymin = -Inf, ymax = Inf), fill = "#EDEAF4") +
  geom_line(data = for_plot(profile), aes(mb, pct, colour = stage, group = sample),
            linewidth = .25, alpha = .45, na.rm = TRUE) +
  geom_line(data = for_plot(means), aes(mb, pct, colour = stage, linetype = stage),
            linewidth = .95, na.rm = TRUE) +
  geom_segment(data = genes, aes(x = start, xend = end, y = 68, yend = 68), linewidth = .55) +
  geom_text(data = genes, aes((start + end)/2, 56, label = label), size = 3.2) +
  facet_grid(assay ~ gene, scales = "free_x", space = "free_x",
             labeller = labeller(gene = as_labeller(c(Rims1 = "Rims1  ·  chr1", Auts2 = "Auts2  ·  chr5")))) +
  scale_colour_manual(values = colors, labels = plot_labels) +
  scale_linetype_manual(values = c(P12 = "dashed", adult = "solid", pilot = "solid"), labels = plot_labels) +
  scale_y_continuous(breaks = c(0, 50, 100)) +
  labs(title = "evoC coverage falls across two FIX alignments",
       subtitle = "Shading marks the aligned span. Horizontal segments mark gene bodies.",
       x = "mm10 position (Mb)", y = "Reference CpGs with a call (%)", colour = NULL, linetype = NULL,
       caption = "Thin lines show libraries and thick lines their means in 15 kb bins. Gaps have no reference CpGs.") +
  theme_classic(base_size = 11) + theme(legend.position = "bottom", panel.spacing = grid::unit(1.3, "lines"),
                                       plot.caption = element_text(hjust = 0))
ggsave(file.path(figures, "patches.pdf"), p, width = 10.8, height = 5.8, device = cairo_pdf)

# 3. A region might touch a span while containing no CpG in it. For
# missingness require at least one reference CpG in the full interval.
fix <- read.delim(file.path(tables, "patch_placements.tsv")) %>% filter(category == "fix")
intervals <- readRDS(file.path(tables, "intervals.rds"))
intervals$touch <- overlaps_bed(intervals, fix)
intervals <- intervals %>% mutate(denominator = nref > 0, all_missing = denominator & all_pools == 0,
  no3 = denominator & seen3 == 0, few = denominator & nref > 2 * all_pools,
  direct = denominator & all_pools > 0, affected = fix_n > 0, direction = coalesce(direction, "na"))
stopifnot(!any(intervals$affected & !intervals$touch))
incomplete <- intervals %>% filter(section == "gene", affected | few) %>% arrange(chrom, start)
scope <- list()
for (panel_name in c("all", "clean")) {
  population <- if (panel_name == "all") intervals else filter(intervals, clean)
  subsets <- list(entire = population, in_FIX = filter(population, affected),
                  outside = filter(population, !affected))
  for (group in names(subsets)) {
    scope[[paste(panel_name, group)]] <- subsets[[group]] %>% group_by(unit = section, direction) %>%
      summarise(panel = panel_name, positions = group, all_records = n(),
        records_with_CG = sum(denominator), any_base_overlap = sum(touch), no_shared = sum(all_missing),
        no_depth3 = sum(no3), fewer_than_half = sum(few), at_least_one = sum(direct),
        adult_ten_none = sum(adult_ten == 0), .groups = "drop")
  }
}
exposure <- bind_rows(scope)
print(filter(exposure, unit == "gene"))
data.table::fwrite(incomplete, file.path(tables, "incomplete_genes.tsv.gz"), sep = "\t", na = "NA")
data.table::fwrite(exposure, file.path(tables, "interval_scope.tsv"), sep = "\t")
cat("Saved profiles and feature denominators in", tables, "and figure in", figures, "\n")
