# 94_claims/section_94q27_scale_limits.R
# Does one normalization rule imply one offset for a chromatin mark?
# Unit    A plotted track, proposed normalization run or fitted scale
# Inputs  24 offsets and scale comparisons, 23co revised workbook coordinates
# Outputs 94_claims/tables/final/ with run, offset, variant and calibration checks
# From research/R run   Rscript 94_claims/section_94q27_scale_limits.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
signatures <- read.delim("24_offsets/tables/signatures.tsv")
groups <- read.delim("24_offsets/tables/summary_by_set.tsv")
estimates <- read.delim("24_offsets/tables/offsets.tsv")
paths <- c(audit = "24_normalization/tables", exact = "24_normalization/tables/exact",
           workbook = "23_peak_coordinates/tables/24_normalization/exact")

# 94q27.1  A decimal grid and a common normalization run answer different questions
# The first check asks which plotted tracks lie on the 0.01 output grid.
# The second tests whether their 99th percentiles agree within a proposed run.
grid <- signatures %>% filter(layer == "plotted") %>%
  mutate(on_grid = frac_on_0p01_grid > .99)
stopifnot(!anyDuplicated(grid$track))
print(count(grid, on_grid))
print(count(filter(grid, !on_grid), set_id))
cohorts <- groups %>% filter(grepl("gst|ctcf", set_id)) %>%
  select(set_id, membership, n_ctrl, n_mut, p99_values, rule_status)
print(cohorts)
write_precise(grid, file.path(out, "track_grid.tsv"))
write_precise(cohorts, file.path(out, "normalization_runs.tsv"))

# 94q27.2  Compare the six offsets beyond the two main figures
# Match run and collection comparisons separately. A rounded value
# shared by both choices is insufficient to identify the estimator.
reported <- data.frame(set_id = c("adult_z", "adult_zub", "adult_k36me3", "gst_adult_all16",
                                  "P12_ub", "P12_me3"), quoted = c(-.22, -.29, -.19, -.21, -.17, .30))
alternatives <- estimates %>% filter(layer == "plotted",
             scheme %in% c("pooled", "paired_mean", "run_paired_mean", "primary_paired_mean")) %>%
  inner_join(reported, by = "set_id", relationship = "many-to-one") %>%
  transmute(set_id, scheme, estimate = log2_offset, quoted,
            compatible = round(log2_offset, 2) == quoted, ratio = 2^log2_offset)
print(alternatives)
write_precise(alternatives, file.path(out, "six_offsets.tsv"))
ub_offset <- filter(estimates, set_id == "adult_ub", layer == "plotted", scheme == "paired_mean")
cat("Adult H2AK119ub plotted offset", ub_offset$log2_offset, "implies",
    100 * (1 - 2^ub_offset$log2_offset), "% lower total under this assumption.\n")

# 94q27.3  Recount the signs across the 22 scale variants
# M8 uses a modeled background bound. The original claim grouped these
# with methods that use observed shares or an invariant reference.
library_results <- function(folder) {
  marks <- read.delim(file.path(folder, "class_effects_summary.tsv")) %>%
    filter(mark == "H2AK119ub", system == "adult")
  offsets <- read.delim(file.path(folder, "genotype_offsets_summary.tsv")) %>%
    filter(mark == "H2AK119ub", system == "adult")
  inner_join(marks, select(offsets, method, offset = mean), by = "method", relationship = "one-to-one") %>%
    mutate(family = sub("^(M[0-9]).*$", "\\1", method), modeled_bound = family == "M8",
           printed_pair = round(ov_up, 2) == .44 & round(ov_down, 2) == -.79)
}
all <- bind_rows(lapply(paths, library_results), .id = "release")
scope <- bind_rows(all = all, without_bounds = filter(all, !modeled_bound), .id = "scope")
counts <- scope %>% group_by(release, scope) %>%
  summarise(variants = n(), families = n_distinct(family), min_offset = min(offset), max_offset = max(offset),
    positive_active = sum(active > 0), positive_ub_up = sum(ov_up > 0), negative_ub_down = sum(ov_down < 0),
    negative_Hox = sum(hox < 0), .groups = "drop")
print(counts)
print(select(filter(all, printed_pair), release, method, ov_up, ov_down))
write_precise(all, file.path(out, "scale_variants.tsv"))
write_precise(counts, file.path(out, "scale_counts.tsv"))

# 94q27.4  Distinguish genotype-only from date-adjusted call counts
# The reported 104–12,082 range is model-specific. Compare all methods
# again with the restored workbook starts, keeping the same BH cutoff.
peaks <- bind_rows(lapply(paths, function(folder)
  read.delim(file.path(folder, "peak_calls_H2AK119ub.tsv"))), .id = "release")
ranges <- peaks %>% group_by(release, design) %>% summarise(methods = n_distinct(method),
      fewest = min(down), most = max(down), min_method = method[which.min(down)],
      max_method = method[which.max(down)], .groups = "drop")
print(ranges)
write_precise(ranges, file.path(out, "call_ranges.tsv"))

# 94q27.5  Calibrate the assay rule against a different biological system
# Fraction recovered is the ratio of fitted and calibrated log2 shifts.
# It measures performance in those ESC libraries, conditional on calibration.
spike <- bind_rows(lapply(paths, function(folder)
    read.delim(file.path(folder, "esc_benchmark.tsv"))), .id = "release") %>%
  filter(mark == "H2AK119ub", method == "M2b_lab_rule_fragments") %>%
  mutate(percent = 100 * S / S_true)
print(spike)
write_precise(spike, file.path(out, "percent_recovered.tsv"))
cat("Saved all scale and peak-call comparisons in", out, "\n")
