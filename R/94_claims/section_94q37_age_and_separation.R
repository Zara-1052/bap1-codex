# 94_claims/section_94q37_age_and_separation.R
# Does an age reversal identify equal fractional loss of H3K27ac separation?
# Unit    A late/early log2 ratio for one library, or a Frank-minus-Zhao contrast
# Inputs  87t13 and 87t15 activity estimates, 37 nuclear history models
# Outputs 94_claims/tables/final/ with control ratios, retention, difference intervals and histories
# From research/R run   Rscript 94_claims/section_94q37_age_and_separation.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
activity <- "87_activity_history/tables"
measured <- read.delim(file.path(activity, "frank_library_values.tsv"))
uncertainty <- read.delim(file.path(activity, "kappa.tsv"))
limits <- read.delim(file.path(activity, "background_limits.tsv"))
uniform <- read.delim(file.path(activity, "kappa_background_sweep.tsv"))
history <- read.delim(file.path(activity, "history_effects.tsv"))
original <- read.delim("37_nuclear/tables/history_direct.tsv.gz")

# 94q37.1  Inspect the change of sign before taking a fraction
# Frank late and early groups have peaks only at P60 or P7.
# Subtract control from mutant at each age. A mutant/control ratio
# *of these log2 contrasts* near one indicates similar separation.
groups <- measured %>%
   group_by(stage, gt) %>%
   summarise(libraries = n(), log2_late_early = mean(frag_RoM), .groups = "drop") %>%
   tidyr::pivot_wider(names_from = gt, values_from = c(libraries, log2_late_early)) %>%
   mutate(effect = log2_late_early_mut - log2_late_early_ctrl,
          retained = log2_late_early_mut / log2_late_early_ctrl,
          fraction_lost = 1 - retained)
print(groups)
write_precise(groups, file.path(out, "late_early_ratios.tsv"))

# 94q37.2  Why the fitted average cannot predict an independent result
# Mutants can move closer to zero at both ages and give opposite-signed
# group effects. Compare loss fractions directly with their uncertainty.
# The t interval uses four groupwise contributions to the variance.
comparisons <- uncertainty %>%
  transmute(series, ctrl_P12, ctrl_adult, eff_P12, eff_adult, kappa_P12, kappa_adult,
       difference = kappa_P12 - kappa_adult, satt_df, t_lo, t_hi, z_lo, z_hi,
       excludes_zero_t = t_lo > 0 | t_hi < 0, excludes_zero_z = z_lo > 0 | z_hi < 0,
       observed = eff_adult - eff_P12, average_loss = (kappa_P12 + kappa_adult) / 2,
       implied = average_loss * (ctrl_P12 - ctrl_adult),
       algebraic_gap = difference * (abs(ctrl_adult) - abs(ctrl_P12)) / 2)
stopifnot(all(comparisons$ctrl_P12 < 0), all(comparisons$ctrl_adult > 0),
          max(abs(comparisons$observed - comparisons$implied - comparisons$algebraic_gap)) < 1e-12)
print(select(comparisons, series, difference, t_lo, t_hi, excludes_zero_z, excludes_zero_t))
write_precise(comparisons, file.path(out, "age_compression.tsv"))

# 94q37.3  A uniform background is bounded by the least dense region
# The training grid can extend beyond this limit while remaining
# numerically finite. Inspect those candidate fractions separately.
limiting <- slice_min(limits, cap, n = 1)
stopifnot(nrow(limiting) == 1L)
sweep <- uniform %>% transmute(lam, valid, limiting_library = limiting$sample,
      cap = limiting$cap, feasible = valid & lam <= cap, diff, t_lo, t_hi)
print(sweep %>% filter(feasible) %>%
       summarise(max_lam = max(lam), min_difference = min(diff), max_difference = max(diff),
                 intervals_spanning_zero = sum(t_lo <= 0 & t_hi >= 0), n = n()))
write_precise(sweep, file.path(out, "age_uniform.tsv"))

# 94q37.4  “Half present” elsewhere concerns the two normal histories
# This compares two different rankings applied to the same libraries,
# separate from the P12 fraction of the canonical dual-mark change in
# 94q08. The first analysis used tracks. The independent review used
# counted fragments and fits adjusted for collection date.
track <- original %>% filter(mark == "ac", model == "all_measured") %>%
  transmute(method, stage, delta, lo, hi)
fragment <- history %>% filter(arm == "direct", grepl("collection", contrast, fixed = TRUE)) %>%
   transmute(method = est, stage = sub("^.*[|]", "", contrast), delta, lo, hi)
times <- bind_rows(track = track, fragments = fragment, .id = "measurement")
proportions <- times %>% select(measurement, method, stage, delta) %>%
  tidyr::pivot_wider(names_from = stage, values_from = delta) %>%
  mutate(percent_of_adult = 100 * P12 / adult)
stopifnot(with(proportions, max(abs(adult - P12 - adult_minus_P12)) < 1e-10))
print(proportions)
write_precise(times, file.path(out, "history_both_ages.tsv"))
write_precise(proportions, file.path(out, "history_fractions.tsv"))
cat("Saved the age contrasts in", out, "\n")
