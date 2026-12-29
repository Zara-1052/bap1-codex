# 94_claims/section_94q28_map_and_tails.R
# Are replication, variance explained and excess local loss supported by the same comparison?
# Unit    A megabase, independent date split or selected peak/control tail
# Inputs  26 background and IgG maps, 28 specificity, 67 remapping diagnostics
# Outputs 94_claims/tables/final/ with model ranges, tail memberships and marker comparisons
# From research/R run   Rscript 94_claims/section_94q28_map_and_tails.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
spatial <- "26_background/tables/maps"
peak <- "28_specificity/tables"
other <- "67_snp_blocks/redteam"
density <- read.delim(file.path(spatial, "map_density_residual.tsv"))
shape <- read.delim("26_igg/tables/spatial/mb_bchange_models.tsv")
masked <- read.delim("26_igg/tables/matched/mb_shape_masked.tsv")
background <- read.delim(file.path(other, "claim3_background_model.tsv"))

# 94q28.1  Compare fitted variance and residual correlation on identical units
# One split contributes two fractions of variance explained and only
# one correlation of the two residual profiles. The three splits overlap.
variants <- bind_rows(
  density %>% transmute(model = "control density spline", split = map_dates,
    a = R2_density_on_A, b = R2_density_on_B, residual_r = r_residuals_A_vs_B, n = n_bins),
  shape %>% transmute(model = predictor, split = map_dates, a = R2_on_A, b = R2_on_B,
                      residual_r = r_residuals_A_vs_B, n),
  background %>% transmute(model = features, split = pair_a, a = R2_a, b = R2_b,
                           residual_r = r_resid, n = NA_integer_))
stopifnot(!anyDuplicated(variants[c("model", "split")]))
ranges <- variants %>% group_by(model) %>%
  summarise(splits = n(), percent_low = 100 * min(a, b), percent_high = 100 * max(a, b),
            residual_low = min(residual_r), residual_high = max(residual_r), .groups = "drop")
print(ranges)
# The original unmasked IgG profiles varied considerably across windows.
# A small correlation with the response need not imply a flat profile.
print(select(masked, variant, n, sd_l1, sd_l2, r_mean_vs_map))
write_precise(variants, file.path(out, "residual_pairs.tsv"))
write_precise(ranges, file.path(out, "map_model_ranges.tsv"))
write_precise(select(masked, variant, n, sd_l1, sd_l2, r_mean_vs_map),
              file.path(out, "IgG_flatness.tsv"))

# 94q28.2  Identify the map and the denominator of each correlation
pairs <- read.delim(file.path(spatial, "regional_maps_correlations.tsv"))
full <- filter(pairs, kind == "within_mark_between_dates", startsWith(a, "H2AK119ub"))
inter <- read.delim(file.path(spatial, "class_date_correlations.tsv")) %>% filter(mark == "ub")
agreement <- bind_rows(inter, data.frame(mark = "ub", cls = "all_quiet", n_mb = unique(full$n_bins),
    between_date_r_min = min(full$pearson), between_date_r_max = max(full$pearson)))
marks <- read.delim(file.path(spatial, "class_mark_correlations.tsv"))
average <- filter(pairs, kind == "date_mean_vs_ub")
marks <- bind_rows(marks, data.frame(cls = "all_quiet", n = unique(average$n_bins),
   ub_me1 = average$pearson[average$b == "H3K27me1Late"], ub_ac = average$pearson[average$b == "H3K27acLate"]))
print(agreement)
print(marks)
write_precise(agreement, file.path(out, "map_correlations.tsv"))
write_precise(marks, file.path(out, "mark_correlations.tsv"))

# 94q28.3  Does the same tail recur in a different assay?
# Use one observation per megabase, and count gene overlaps separately.
# The local gene names describe these chosen extremes. They did not form
# an a priori list. A low mapping-quality fraction is retained for each.
genes <- read.delim(file.path(peak, "megabase/extreme_genes.tsv"))
quality <- read.delim(file.path(other, "claim3_extreme_bins_cross_mark.tsv"))
extremes <- genes %>% left_join(select(quality, chrom, mb, lowq_frac, lowq_frac_pct),
  by = c("chrom", "mb"), relationship = "one-to-one")
print(extremes %>% group_by(side) %>% summarise(megabases = n(), olfactory = sum(n_Olfr),
      vomeronasal = sum(n_Vmn), available = sum(!is.na(lowq_frac)), lowq = mean(lowq_frac, na.rm = TRUE)))
ac_tail <- read.delim(file.path(other, "claim3_tail_other_marks.tsv")) %>%
  filter(tail == "loss", mark == "H3K27acLate") %>%
  mutate(also_ub_date = as.character(date) %in% sub("^.* ", "", c(full$a, full$b)))
print(ac_tail)
compartments <- read.delim(file.path(spatial, "map_pc1.tsv"))
pc_means <- compartments %>% group_by(q) %>% summarise(n = n(), mean_map = mean(ub_map), .groups = "drop")
print(pc_means)
write_precise(extremes, file.path(out, "extreme_regions.tsv"))
write_precise(ac_tail, file.path(out, "other_mark_tail.tsv"))
write_precise(pc_means, file.path(out, "compartment_means.tsv"))

# 94q28.4  Two different populations were ranked in the loss-tail comparison
# The 5% tail uses inactive control me3 domains. The other analysis selects
# as many peaks from the entire DiffBind consensus as in its called-down set.
# Both are measured on the dates left out of the ranking.
tail_comparisons <- function(version) {
  folder <- file.path(peak, version)
  domains <- read.delim(file.path(folder, "summary/tails_summary.tsv")) %>%
    filter(subset == "me3_no_active", ref == "q01", direction == "loss", rank == "raw",
           tmin == 10, tail == .05, cre == "cre_excluded")
  consensus <- read.delim(file.path(folder, "summary/diffbind_heldout_summary.tsv")) %>%
    filter(ref == "q01", direction == "loss", rank == "raw", tmin == 10,
           null %in% c("peaks", "primary_Tmatched"))
  stopifnot(nrow(domains) == 1L, nrow(consensus) == 2L)
  data.frame(population = c("5 percent of me3-only domains", "down-sized consensus tail"),
    peak = c(domains$held, consensus$held[consensus$null == "peaks"]),
    quiet = c(domains$quiet_held, consensus$held[consensus$null == "primary_Tmatched"])) %>%
    mutate(excess = peak - quiet)
}
tails <- bind_rows(earlier = tail_comparisons("local"), revised = tail_comparisons("corrected"),
                   .id = "version")
local <- bind_rows(earlier = read.delim(file.path(peak, "local/sensitivity/aggregate_domains.tsv")),
                  revised = read.delim(file.path(peak, "corrected/sensitivity/aggregate_domains.tsv")),
                  .id = "version") %>% filter(ref == "local250", subset == "all")
print(tails)
print(local)
write_precise(tails, file.path(out, "separate_tail_populations.tsv"))
write_precise(local, file.path(out, "local_reference.tsv"))
cat("Saved the map and local comparison choices in", out, "\n")
