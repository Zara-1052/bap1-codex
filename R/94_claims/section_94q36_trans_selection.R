# 94_claims/section_94q36_trans_selection.R
# Which RING1B trans pairs underlie the two estimates of weakening?
# Unit    One pair of 100 kb bins, one mouse, or one earlier TAD
# Inputs  39q, 39r and 39s selection versions, 24ag domain sensitivity
# Outputs 94_claims/tables/final/ with call, proportion and correlation comparisons
# From research/R run   Rscript 94_claims/section_94q36_trans_selection.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
contacts <- "39_trans/tables"
signals <- "24_consumers/tables"
runs <- read.delim(file.path(contacts, "fit_settings.tsv"))
tested <- read.delim(file.path(contacts, "network_calls.tsv.gz"))
comparisons <- read.delim(file.path(contacts, "ring_selection.tsv"))
origins <- read.delim(file.path(contacts, "ring_split.tsv"))
pooled <- read.delim(file.path(contacts, "pooled_thresholds.tsv"))
animals <- read.delim(file.path(contacts, "per_animal.tsv"))

# 94q36.1  Does correcting the inverse bias always reduce the number of calls?
# The early code marked out-of-bounds weights as −1. Two such values
# multiply to 1 in the trans branch, leaving a raw count threshold.
# The percentage concerns locus weights. Counts from those loci still
# entered the trans test. Distinguish the two proposed replacement models.
versions <- filter(tested, policy %in% c("q_file", "q_corr_all", "plus_spline"))
reference <- filter(versions, policy == "q_file") %>%
   transmute(id, bin1, bin2, raw = TRUE)
membership <- left_join(versions, reference, by = c("id","bin1","bin2"), relationship = "many-to-one") %>%
   mutate(raw = !is.na(raw))
support <- runs %>% filter(run == "fig7_100kb") %>%
  transmute(id = paste(timepoint, cond, sep = "_"), loci_total, loci_discarded,
    discarded_percent = 100 * loci_discarded / loci_total)
changes <- membership %>% group_by(id, policy) %>%
  summarise(calls = n(), earlier_members = sum(raw), added = sum(!raw),
            minimum = min(contactCount), .groups = "drop") %>%
  group_by(id) %>% mutate(original = calls[policy == "q_file"],
        dropped = original - earlier_members, percent_change = 100 * (calls / original - 1)) %>%
  ungroup() %>% left_join(support, by = "id", relationship = "many-to-one")
print(select(changes, id, policy, calls, original, dropped, added, minimum, percent_change))
write_precise(changes, file.path(out, "trans_calls.tsv"))

# 94q36.2  Separate calls in one genotype from a pooled count threshold
# The archived 484 pairs were called in at least one genotype. A
# control-only call may select unusually strong control signal. A
# threshold on the pooled count uses both genotypes symmetrically.
early <- filter(origins, policy == "q_file")
observed <- filter(early, selection == "all")
print(select(early, selection, n_finite, lost, gained, fraction_weaker))
age_choice <- comparisons %>%
  filter(policy %in% c("q_file", "q_corr_all"), source == "selected_at_P13") %>%
  select(policy, n_ring_pairs, n_finite, lost, gained, zero, fraction_weaker)
brackets <- pooled %>% filter(pooled_min %in% c(15,20)) %>%
  mutate(published_n = observed$n_finite, difference_n = n - published_n,
         excess_percentage_points = 100 * (observed$fraction_weaker - frac_weakened),
         summed_ratio_multiple = observed$log2_ratio_sums / log2_sum_OE,
         median_multiple = observed$median_log2 / median_log2)
stopifnot(min(brackets$difference_n) < 0, max(brackets$difference_n) > 0)
print(age_choice)
print(brackets)
write_precise(early, file.path(out, "trans_origin.tsv"))
write_precise(age_choice, file.path(out, "trans_P13_selection.tsv"))
write_precise(brackets, file.path(out, "trans_brackets.tsv"))

# 94q36.3  Animals and pairs have different denominators
# Each cutoff tests the same three controls and three mutants.
# Check complete separation before quoting the smallest possible
# one-sided allocation P value, which is 1 / choose(6, 3).
per_mouse <- animals %>% group_by(pooled_min) %>%
  summarise(n_ctrl = sum(geno == "ctrl"), n_mut = sum(geno == "mut"),
     max_mut = max(mean_OE[geno == "mut"]), min_ctrl = min(mean_OE[geno == "ctrl"]),
     log2_contrast = log2(mean(mean_OE[geno == "mut"]) / mean(mean_OE[geno == "ctrl"])),
     .groups = "drop") %>%
  mutate(separated = max_mut < min_ctrl, assignments = choose(n_ctrl + n_mut, n_mut),
         separated_p = if_else(separated, 1/assignments, NA_real_))
print(per_mouse)
write_precise(per_mouse, file.path(out, "trans_per_mouse.tsv"))

# 94q36.4  A different question concerned linear changes over TADs
# This calculation was for an earlier, subsequently dropped panel.
# The quoted sensitivity range omits the unadjusted 0 row. Preserve
# it separately. The more detailed grid locates the majority crossover.
tads <- read.delim(file.path(signals, "q2_sensitivity.tsv")) %>%
  filter(scope == "span") %>% mutate(lab = offset_removed == 0)
grid <- read.delim(file.path(signals, "v3_q2_hic.tsv")) %>%
  filter(scope == "span") %>% arrange(desc(factor_removed))
rise <- which(grid$n_gain > grid$n / 2)[1]
stopifnot(rise > 1L)
crossing <- grid[c(rise-1, rise), ]
print(tads)
print(crossing)
write_precise(tads, file.path(out, "legacy_TAD.tsv"))
write_precise(crossing, file.path(out, "legacy_TAD_majority.tsv"))
cat("Saved the archived contact and TAD comparisons in", out, "\n")
