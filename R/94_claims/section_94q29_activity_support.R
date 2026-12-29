# 94_claims/section_94q29_activity_support.R
# Are the activity trends restricted to one fragment length or independently sampled tissue?
# Unit    An element-activity decile, overlapping CRE, assay date or within-date replicate difference
# Inputs  28 red-team activity and 28 spike contrasts, 22g and 24f counts, 27 calibration
# Outputs 94_claims/tables/final/ with domain-specific denominators and assay-level changes
# From research/R run   Rscript 94_claims/section_94q29_activity_support.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
classes <- read.delim("28_redteam/tables/claim2_decile_effects.tsv", check.names = FALSE)
cells <- read.delim("28_redteam/tables/claim2_element_granule_share.tsv.gz")
dates <- read.delim("22_ubiquitin/tables/library_key.tsv")
factors <- read.delim("24_scale/tables/trace/factors.tsv")
spike <- read.delim("28_spike/tables/precision/replicate_duplicates.tsv")
esc <- read.delim("27_esc/tables/composition/nonvector/pair_effects.tsv")

# 94q29.1  Compare the first and last activity groups for each length
# This stratification uses all controls and is distinct from the
# date-held analysis in 94q06. Compare the element and ring separately.
endpoints <- classes %>% filter(grepl("by control ac_cpm decile$", table), decile %in% c(1, 10)) %>%
  select(table, decile, n, body_sub, body_mono, body_di, body_all, ring_all) %>%
  tidyr::pivot_longer(starts_with(c("body_", "ring_")), names_to = "measurement", values_to = "value") %>%
  group_by(table, measurement) %>% summarise(low = value[decile == 1], high = value[decile == 10],
      difference = high - low, .groups = "drop")
print(endpoints)
write_precise(endpoints, file.path(out, "length_endpoints.tsv"))

# 94q29.2  The granule comparison needs an overlapping reference CRE
# An absent atlas measurement cannot be counted as low accessibility.
screen <- read.delim("94_claims/tables/activity/element_support.tsv.gz") %>%
  filter(base_ok) %>% left_join(cells, by = "id", relationship = "one-to-one")
support <- screen %>% summarise(eligible = n(), measured = sum(!is.na(granule_share)),
    absent = sum(is.na(granule_share)), below_half = sum(granule_share < .5, na.rm = TRUE),
    exactly_half = sum(granule_share == .5, na.rm = TRUE),
    at_least_half = sum(granule_share >= .5, na.rm = TRUE),
    below_70 = sum(granule_share < .7, na.rm = TRUE))
print(support)
write_precise(support, file.path(out, "granule_support.tsv"))
write_precise(select(screen, id, granule_share, p63_counts, share_band), file.path(out, "granule_sites.tsv.gz"))
collections <- dates %>% filter(stage == "adult", mark %in% c("me1", "ub", "ac")) %>% distinct(mark, date)
overlap <- collections %>% filter(mark == "me1") %>%
  mutate(also_ub = date %in% collections$date[collections$mark == "ub"],
         also_ac = date %in% collections$date[collections$mark == "ac"])
print(overlap)
write_precise(overlap, file.path(out, "me1_collections.tsv"))

# 94q29.3  Compare the final normalization pass for the May 2025 pairs
# Mutant and control factors enter as a ratio within a numbered pair.
# Earlier dates may already have transformations in the input tracks.
may <- factors %>% filter(date == "2025-05-14") %>%
  transmute(pair = as.integer(sub("^[^0-9]+", "", lib)), genotype,
            denominator = lab_rule_nf_on_input_tracks) %>%
  tidyr::pivot_wider(names_from = genotype, values_from = denominator) %>%
  mutate(ratio = mut / ctrl, log_ratio = log2(ratio))
print(may)
write_precise(may, file.path(out, "May_factors.tsv"))

# 94q29.4  Measure variability between duplicate libraries on the same date
# For independent errors of common variance, a difference has twice the
# variance of one observation. The historical calculation assumes mean zero.
spread <- spike %>% filter(quantity == "same-date same-genotype replicate difference") %>%
   group_by(mark) %>% summarise(duplicates = n(), sd_estimate = sqrt(mean(value^2) / 2),
                                largest = max(abs(value)), .groups = "drop")
print(spread)
write_precise(spread, file.path(out, "spike_spread.tsv"))

# 94q29.5  The calibrated ESC comparison uses linear fold changes
fold <- esc %>% filter(mark == "ub", mode == "all", mask == "esc", group %in% c("quiet", "active")) %>%
  transmute(pair, group, log2_rx, fold = 2^log2_rx, fly_only = 2^log2_fly)
print(fold)
write_precise(fold, file.path(out, "ESC_folds.tsv"))
cat("Saved measured element, tissue and replicate support in", out, "\n")
