# 94_claims/section_94q43_first_sensitivities.R
# How strongly did the early conclusions depend on the reference and donor?
# Unit    One spike comparison, mismatch library, control selection or domain set
# Inputs  22 sensitivity, 28 spike, 28 specificity, 28 activity and 67 mismatch tables
# Outputs 94_claims/tables/first/ with the early bounds and their support
# From research/R run   Rscript 94_claims/section_94q43_first_sensitivities.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/first"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
normalization <- "28_redteam/tables"
spike <- "28_spike/tables"
regions <- "22_ubiquitin/tables"
calibration <- read.delim(file.path(spike,"expansion/per_library_log2.tsv"))
control <- read.delim(file.path(spike,"checks/control_shares.tsv"))
mismatch <- read.delim("67_snp_blocks/redteam/mismatch_bands.tsv")
sensitivity <- read.delim(file.path(normalization, "scale_sensitivity.tsv"))

# 94q43.1  The reference population changes the removed fraction
# Excluding regions called as gains uses the genotype comparison
# itself. Hold the percentile at 0.99. Compare exclusion from the
# same autosomal population with exclusion relative to the lab run.
excluded <- filter(sensitivity, statistic %in% c("outside_up_q0.99","outside_up_and_active_q0.99"))
baseline <- filter(sensitivity, statistic == "all_q0.99")
lab <- filter(sensitivity, statistic == "log2 total (lab offset)")
stopifnot(nrow(lab) == 1L, nrow(baseline) == 1L)
comparison <- excluded %>% transmute(statistic, offset_mean, lab = lab$offset_mean,
  same_support = baseline$offset_mean, versus_lab = 100 * (1 - offset_mean / lab),
  versus_support = 100 * (1 - offset_mean / same_support))
print(comparison)
write_precise(comparison, file.path(out,"called_exclusion.tsv"))

# 94q43.2  Does the extra fraction of domain fragments have a stable sign?
# First inspect the original six-split comparison. Domain and matched-
# quiet fractions have the same units. Subtract to get percentage points.
# Clipping exclusions within chromosomes changes the reference.
# Contrast keeping the original locations with drawing new windows.
read_bands <- function(version) {
  read.delim(file.path("28_specificity/tables",version,"summary/band_summary.tsv")) %>%
    filter(subset == "me3_no_active", tmin == 10, cre == "cre_excluded",
       band == "primary", direction == "loss", ref %in% c("q01","q0","local250")) %>%
    transmute(ref, n_peaks, domain = 100 * ctrl_frag_frac, matched = 100 * null_ctrl_frag_frac,
              excess_pp = domain - matched, min_pp = 100 * net_ctrl_min, max_pp = 100 * net_ctrl_max)
}
bands <- bind_rows(earlier = read_bands("local"), fixed_draws = read_bands("fixed"),
                   redrawn = read_bands("corrected"), .id = "version")
print(bands)
write_precise(bands, file.path(out,"fragment_excess.tsv"))
# Read filter and reference genome are different checks. The full
# mm10 mapping sensitivity involved only three of the six pairs.
references <- bind_rows(
   filters = read.delim(file.path(regions, "sensitivity/filters_summary.tsv")),
   remap = read.delim(file.path(regions, "sensitivity/fullmm10_summary.tsv")),
   flank = read.delim(file.path(regions, "sensitivity/flank_summary.tsv")), .id = "test") %>%
  filter(group == "me3_only_minus_quiet")
print(references %>% group_by(test) %>% summarise(low = min(mean_over_dates), high = max(mean_over_dates)))
exact <- read.delim(file.path(regions,"geometry/comparison_date_effects.tsv")) %>%
  filter(variant == "exact") %>% arrange(desc(max_abs_diff_any_date))
print(head(exact))
write_precise(references, file.path(out,"domain_sensitivity.tsv"))
write_precise(exact, file.path(out,"region_geometry.tsv"))

# 94q43.3  Compare a dose range over libraries with the uncertainty over dates
# The quoted 170-fold range is across libraries. Estimate each
# genotype contrast in log2(mouse / E. coli) within the same date.
ub <- filter(calibration, mark == "H2AK119ub")
dose <- ub %>% group_by(collection_date) %>%
   summarise(geo_mean = 2^mean(log2(ecoli_fraction_of_mouse)),
      difference = mean(log2_mouse_over_ecoli[genotype == "mut"]) -
        mean(log2_mouse_over_ecoli[genotype == "ctrl"]), .groups = "drop")
spread <- dose %>% summarise(library_fold = max(ub$ecoli_fraction_of_mouse) / min(ub$ecoli_fraction_of_mouse),
     date_fold = max(geo_mean) / min(geo_mean), n = n(), effect = mean(difference),
     half = qt(.975, n-1) * sd(difference) / sqrt(n), lower = effect - half, upper = effect + half)
print(dose)
print(spread)
write_precise(dose, file.path(out,"spike_dates.tsv"))
write_precise(spread, file.path(out,"spike_span.tsv"))

# 94q43.4  The July animal has a marker without a mutant-like peak share
# Keep it out of the five other controls' range. Its Cre read count
# measures concordant pairs. A separate sequence search counted mates.
shares <- control %>% filter(mark == "H2AK119ub") %>%
  mutate(group = if_else(library == "H2AK119ubLateCtrl3", "Ctrl3", genotype)) %>%
  group_by(basis, group) %>% summarise(libraries = n(), cre_low = min(cre_pairs), cre_high = max(cre_pairs),
             gain_low = min(s_ov_up), gain_high = max(s_ov_up), .groups = "drop")
print(shares)
write_precise(shares, file.path(out,"Ctrl3_marker.tsv"))

# 94q43.5  The earlier mismatch analysis had a smaller denominator
# The original chr8:30–43 Mb statement compared subsampled libraries,
# including multiple assays. The same control can appear more than once.
# Use threefold, the earlier run threshold, to describe the high group.
# All observed ratios lie well away from that boundary.
snp <- read.delim("67_snp_blocks/tables/libraries.tsv")
block <- mismatch %>% select(lib, pooled_chr8_30_43, median_chr8_30_43) %>%
   left_join(select(snp, lib, genotype, assay), by = "lib", relationship = "one-to-one") %>%
   mutate(high_pool = pooled_chr8_30_43 >= 3, high_median = median_chr8_30_43 >= 3)
stopifnot(!anyNA(block$genotype))
print(filter(block, !high_pool))
frequencies <- block %>% group_by(genotype) %>% summarise(libraries = n(),
       high = sum(high_pool), low_ratio = min(pooled_chr8_30_43[high_pool]),
       high_ratio = max(pooled_chr8_30_43[high_pool]), discordant = sum(high_pool != high_median),
       .groups = "drop")
print(frequencies)
write_precise(block, file.path(out,"mismatch_libraries.tsv"))
write_precise(frequencies, file.path(out,"mismatch_summary.tsv"))
cat("Saved the early reference and library sensitivities in", out, "\n")
