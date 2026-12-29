# 94_claims/section_94q21_figure_revisions.R
# Which measurements changed when one RING1B pair moved out of the mean bar?
# Unit    A paired mutant-to-control log2 share ratio in a plotted class
# Inputs  25f unit effects, 25g Hox, 25s plotted points, 94q10 density comparisons, 92o starts
# Outputs 94_claims/tables/figures/ with reconstructed means, ranges and sensitivity points
# From research/R run   Rscript 94_claims/section_94q21_figure_revisions.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/claim_values.R")
out <- "94_claims/tables/figures"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
assays <- "25_assays/tables"
recount <- "92_provenance/tables/overlay/assays"
units <- read.delim(file.path(assays, "share/unit_effects.tsv"))
hox <- read.delim(file.path(assays, "excess/hox_pair_effects.tsv"))
plotted <- read.delim(file.path(assays, "plots/polycomb_points.tsv"))
workbook <- read.delim(file.path(recount, "plots/polycomb_points.tsv"))
labels <- c(me3_only = "H3K27me3-only domains", hox = "Hox clusters",
            ov_down = "DiffBind H2AK119ub down", ov_up = "DiffBind H2AK119ub up",
            active = "Control active sites", quiet = "Quiet chromatin")

# 94q21.1  Match the Hox observations by full pair ID
# Earlier exports used six significant digits for the class means and
# five for Hox. Each release condition was evaluated on its own input
# precision. Hox and a genomic class can refer to overlapping bases.
classes <- units %>% filter(assay == "RING1B_adult", route == "pairs", dedup == "unique",
                            definition == "historical", unit_type == "pair") %>%
  select(pair = unit, me3_only, ov_down, ov_up, active, quiet)
clusters <- filter(hox, assay == "RING1B_adult") %>% select(pair, hox = log2_share_ratio)
unmatched <- bind_rows(anti_join(classes, clusters, by = "pair"), anti_join(clusters, classes, by = "pair"))
if (nrow(unmatched)) {
  print(unmatched)
  stop("Different RING1B pair IDs in the Hox comparison")
}
points <- classes %>% mutate(across(-pair, ~ published_digits(.x, 6))) %>%
  left_join(mutate(clusters, hox = published_digits(hox, 5)), by = "pair", relationship = "one-to-one") %>%
  tidyr::pivot_longer(-pair, names_to = "group", values_to = "log_ratio") %>%
  mutate(class = unname(labels[group]), included = startsWith(pair, "260810_"))
stopifnot(identical(unique(points$pair[!points$included]), "260430_p4"),
          n_distinct(points$pair[points$included]) == 3)
print(filter(points, group == "ov_up"))
write_precise(points, file.path(out, "RING1B_points.tsv"))

# 94q21.2  Reconstruct the three-pair bar and the historical four-pair mean
# The single 260430 pair remains visible but receives no weight in the
# three-pair estimate. Save it as a distinct class-by-pair value.
panel <- points %>% group_by(class, included) %>% summarise(n_units = n(), mean = mean(log_ratio),
  min = min(log_ratio), max = max(log_ratio), .groups = "drop")
four <- panel %>% group_by(class) %>%
  summarise(primary = mean[included], earlier = mean[!included],
            previous_mean = (3 * primary + earlier) / 4, difference = primary - previous_mean,
            .groups = "drop")
print(four)
write_precise(panel, file.path(out, "RING1B_summary.tsv"))
write_precise(four, file.path(out, "RING1B_four_pairs.tsv"))

# 94q21.3  Separate the pair correction from the genomic start
# correction. Recalculate all panel means from plotted points, retaining
# individual open markers and the other four assays.
source_points <- bind_rows(historical = filter(plotted, version == "pooled"),
  three_pairs = filter(plotted, version == "recorded"),
  consistent_overlay = filter(plotted, version == "readable"),
  workbook = filter(workbook, version == "readable"), .id = "release")
means <- source_points %>% group_by(release, panel, assay, class, included) %>%
   summarise(n_units = n(), mean = mean(value), min = min(value), max = max(value), .groups = "drop")
movement <- means %>% filter(included) %>% select(release, panel, class, mean) %>%
  tidyr::pivot_wider(names_from = release, values_from = mean) %>%
  mutate(pair_rule = three_pairs - historical, readable_and_precision = consistent_overlay - three_pairs,
         changed_starts = workbook - consistent_overlay,
         sign_changed = sign(workbook) != sign(historical))
print(filter(movement, abs(pair_rule) > 0))
write_precise(means, file.path(out, "polycomb_panels.tsv"))
write_precise(movement, file.path(out, "plotting_changes.tsv"))
cat("Saved the RING1B bar and alternative denominators in", out, "\n")
