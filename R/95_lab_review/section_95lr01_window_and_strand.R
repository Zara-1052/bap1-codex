# 95_lab_review/section_95lr01_window_and_strand.R
# Why are the DNA changes in the first table different from the figure?
# Unit: one held-out adult DNA pool comparison in one discovery screen.
# Inputs: 55b assignments, 65ge14 read matches, 79g shared-CpG estimates.
# Outputs: tables/window_levels.tsv, adult_contrasts.tsv, strand_effects.tsv,
# site_coverage.tsv and shared_pairs.tsv.
# Working directory: research/R
# Rscript 95_lab_review/section_95lr01_window_and_strand.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "95_lab_review/tables"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
main <- "55_regulatory/tables/gain_quadratic_main_assignments.tsv.gz"
ub <- "65_gst_exposure/tables/exposure_means.tsv"
same <- "79_same_sites/tables/assignments.tsv"
names_by_arm <- c(case = "KR", other = "Ac")
pairs <- c("F1", "F2", "M1", "M2")

# 1. KR requires gains of both H3K4me3 and RING1B. Ac requires loss of
# H3K27ac. Neither group allows membership in the other. Check the levels
# before taking a difference. Early and adult pools are different samples.
assignments <- read.delim(main, check.names = FALSE)
primary <- assignments %>% filter(contrast == "KR_vs_Ac", arm %in% names(names_by_arm),
    (mode == "core" & model == "calibrated") |
    (mode == "common" & model %in% c("calibrated", "full"))) %>%
    mutate(group = unname(names_by_arm[arm]), pair = paste0(test_sex, 3L - adult),
           adult_points = total_adult_mut - total_adult_ctrl,
           hydroxy_points = hmc_adult_mut - hmc_adult_ctrl)
print(primary %>% filter(mode == "core", pair == "F1") %>%
    select(early, adult, group, pair, total_P12_ctrl, total_adult_ctrl, total_adult_mut, adult_points))
multiplicity <- primary %>% count(mode, model, group, pair)
if (any(multiplicity$n != 2) || nrow(multiplicity) != 24L) {
    print(multiplicity); stop("Check repeated adult pools")
}
levels_by_group <- primary %>% group_by(mode, model, group) %>%
    summarise(P12_control = mean(total_P12_ctrl), adult_control = mean(total_adult_ctrl),
              adult_mutant = mean(total_adult_mut), total_points = mean(adult_points),
              hmCG_points = mean(hydroxy_points), .groups = "drop")
print(levels_by_group)
write_precise(levels_by_group, file.path(out, "window_levels.tsv"))

# 2. Adjusting for the other mutant chromatin measurements asks a
# narrower question. Compare the two models under common eligibility
# to avoid attributing a population change to that adjustment.
pools <- primary %>% group_by(mode, model, group, pair) %>%
    summarise(points = mean(adult_points), .groups = "drop")
# An independent matching analysis requires an increase in relative
# H2AK119ub read counts, using six chromatin pairs. Its weights differ.
read_matched <- read.delim(ub) %>% filter(pairs == 6, omitted == "none") %>%
    mutate(pair = paste0(test_sex, 3L - adult))
read_pairs <- read_matched %>% group_by(group = arm, pair) %>%
    summarise(points = mean(amount), exposure_log2 = mean(exposure), screens = n(), .groups = "drop")
stopifnot(nrow(read_pairs) == 8L, all(read_pairs$screens == 2L))
print(read_pairs)
write_precise(read_pairs, file.path(out, "positive_ub_pairs.tsv"))
all_pairs <- bind_rows(pools, read_pairs %>%
    transmute(mode = "positive", model = "ub_reads", group, pair, points)) %>%
    tidyr::pivot_wider(names_from = group, values_from = points) %>% mutate(KR_minus_Ac = KR - Ac)
stopifnot(nrow(all_pairs) == 16L, !anyNA(all_pairs), setequal(all_pairs$pair, pairs))
contrasts <- all_pairs %>% group_by(mode, model) %>%
    summarise(KR = mean(KR), Ac = mean(Ac), KR_minus_Ac = mean(KR_minus_Ac), .groups = "drop")
print(contrasts)
write_precise(all_pairs, file.path(out, "window_pairs.tsv"))
write_precise(contrasts, file.path(out, "adult_contrasts.tsv"))

# 3. To compare strands across the two assays, keep positions with both
# strands assayed. The retained mass is a fraction of original window
# weight. It need not equal the fraction of windows or of genomic CpGs.
common <- read.delim(same) %>% filter(mode == "core", label == "all")
print(common %>% filter(arm == "KR", pair == "F1") %>%
    select(arm, screen, pair, sites, windows, original_windows, mass, T_d_mean, T_d_slope))
coverage <- common %>% group_by(arm) %>%
    summarise(min_sites = min(sites), max_sites = max(sites),
              min_windows = min(windows), max_windows = max(windows),
              min_weight_pct = min(mass) * 100, max_weight_pct = max(mass) * 100,
              adult_control_pct = mean(T_ctrl_mean), .groups = "drop")
print(coverage)
write_precise(coverage, file.path(out, "site_coverage.tsv"))

# 4. Each pair supplies two observations with the early discovery pool
# changed. Average those before comparing the four pairs. Mean changes
# are in percentage points, strand slopes in points per score SD.
shared_pairs <- common %>% tidyr::pivot_longer(
    matches("^(T|EM|M|H)_d_(mean|slope)$"), names_to = c("assay", "metric"),
    names_pattern = "^(.+)_d_(.+)$", values_to = "estimate") %>%
    group_by(arm, pair, assay, metric) %>%
    summarise(n_screens = n_distinct(screen), estimate = mean(estimate), .groups = "drop")
stopifnot(nrow(shared_pairs) == 64L, all(shared_pairs$n_screens == 2L))
effects <- shared_pairs %>% group_by(arm, assay, metric) %>%
    summarise(value = mean(estimate), positive = sum(estimate > 0), negative = sum(estimate < 0),
              .groups = "drop")
print(effects)
write_precise(shared_pairs, file.path(out, "shared_pairs.tsv"))
write_precise(effects, file.path(out, "strand_effects.tsv"))
cat("Saved the window and shared-site contrasts in", out, "\n")
