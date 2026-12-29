# 94_claims/section_94q22_reference_choices.R
# Do the revised RING1B estimates exceed contrasts between controls?
# Unit    An observed RING1B pair, control comparison or historical two-pair group
# Inputs  25l–n labelled and crossed controls, compartment-adjusted effects and 92o equivalents
# Outputs 94_claims/tables/figures/ with the control range, pooled estimates and endpoint identities
# From research/R run   Rscript 94_claims/section_94q22_reference_choices.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
root <- "25_assays/tables/ring"
recount <- "92_provenance/tables/overlay/assays/ring"
out <- "94_claims/tables/figures"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
main <- read.delim(file.path(root, "cross_pairs.tsv")) %>% filter(release == "current")
workbook <- read.delim(file.path(recount, "cross_pairs.tsv")) %>% filter(release == "current")
profiles <- read.delim(file.path(root, "pooled_mean_shares.tsv"))
labelled <- read.delim(file.path(root, "ring1b_by_pair.tsv")) %>% filter(version == "primary")
matched <- read.delim(file.path(root, "compartment_by_pair.tsv")) %>%
  filter(pc == "all", focal == "me3_only")

# 94q22.1  Compare the magnitude with three control pairings
# The historical report used a symmetric ± maximum for Hox. Three
# control pairings alone cannot establish the tail probability.
crossed <- bind_rows(as_read = main, workbook = workbook, .id = "start_rule")
controls <- filter(crossed, kind == "ctrl-ctrl")
exposed <- filter(crossed, kind %in% c("labelled", "cross"))
null <- controls %>% group_by(start_rule) %>% summarise(pairs = n(),
   hox_max_abs = max(abs(adj_hox)), up_min = min(adj_ov_up), up_max = max(adj_ov_up), .groups = "drop")
estimates <- crossed %>% filter(kind %in% c("labelled", "labelled_p4")) %>%
  group_by(start_rule) %>% summarise(three = mean(adj_hox[kind == "labelled"]), four = mean(adj_hox),
     raw_up = mean(raw_ov_up[kind == "labelled"]), negative_up = sum(raw_ov_up[kind == "labelled"] < 0),
     adjusted_up = mean(adj_ov_up[kind == "labelled"]), .groups = "drop")
control_test <- inner_join(null, estimates, by = "start_rule", relationship = "one-to-one") %>%
  mutate(three_inside = abs(three) <= hox_max_abs, four_inside = abs(four) <= hox_max_abs)
print(as.data.frame(control_test))
write_precise(control_test, file.path(out, "control_range.tsv"))
write_precise(exposed, file.path(out, "all_nine_pairs.tsv"))

# 94q22.2  Average three contrasts or form a single pooled control
# The two operations differ for a nonlinear signal-fraction adjustment.
# The pooled-share diagnostic used the binned Hox span. Keep its own
# per-control estimates alongside its pooled result.
pooled <- filter(profiles, reference == "pooled_mean_shares") %>%
  select(library, pooled = adj_hox, pooled_up = adj_ov_up, pooled_down = adj_ov_down)
individual <- filter(profiles, reference != "pooled_mean_shares") %>% group_by(library) %>%
  summarise(n = n(), mean_contrast = mean(adj_hox), smallest = min(adj_hox), largest = max(adj_hox),
    mean_up = mean(adj_ov_up), mean_down = mean(adj_ov_down), .groups = "drop")
comparison <- left_join(individual, pooled, by = "library", relationship = "one-to-one") %>%
  mutate(pooling_change = pooled - mean_contrast)
print(select(comparison, library, n, mean_contrast, pooled, pooling_change))
write_precise(comparison, file.path(out, "pooled_controls.tsv"))

# 94q22.3  Locate the earlier −0.08 and −0.77 pair summaries
# These historical groups were formed after a provisional genotype
# inference that was withdrawn. Use pair numbers only. The older
# matched-domain calculation and raw Hox ratios measure different loci.
partition <- function(x) ifelse(x %in% c("p1", "p2"), "p1_p2", "p3_p4")
raw <- labelled %>% transmute(measurement = "raw Hox", pair, value = raw_hox)
compartment <- matched %>% transmute(measurement = paste("matched domain", version),
                   pair = sub("^.*_", "", pair), value = contrast)
by_measure <- bind_rows(raw, compartment) %>% mutate(pair_set = partition(pair)) %>%
  group_by(measurement, pair_set) %>% summarise(pairs = n(), mean = mean(value), .groups = "drop")
print(by_measure)
write_precise(by_measure, file.path(out, "historical_pair_groups.tsv"))

# 94q22.4  Place the individual values beside the quiet-signal ratio
# The correlation describes four pairs, with no precision for attributing
# a mechanism to the same-date differences.
per_pair <- labelled %>% arrange(pair) %>%
  select(pair, date, R_quiet, raw_hox, raw_domains, raw_ub_up, raw_ub_down, adj_hox, adj_ub_up, adj_ub_down)
agreement <- data.frame(n = nrow(per_pair), hox_r = cor(per_pair$R_quiet, per_pair$raw_hox),
                        domain_r = cor(per_pair$R_quiet, per_pair$raw_domains))
print(agreement)
write_precise(per_pair, file.path(out, "pair_profiles.tsv"))
write_precise(agreement, file.path(out, "quiet_correlations.tsv"))
cat("Saved comparisons of the control and measurement definitions in", out, "\n")
