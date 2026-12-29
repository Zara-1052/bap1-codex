# 94_claims/section_94q32_GST_age_and_scale.R
# What does the young GST bound refer to, and how much of the gene-body change depends on scale?
# Unit    One GST region set, library batch, or gene-profile summary
# Inputs  65gy library contrasts, 65gs fixed-window and gene-body estimates
# Outputs 94_claims/tables/final/ with explicit populations, upper bounds and pooling choices
# From research/R run   Rscript 94_claims/section_94q32_GST_age_and_scale.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
young <- "65_gst_young/tables"
scale <- "65_gst_scale/tables"
effects <- read.delim(file.path(young, "effects_aggregate.tsv"))
window <- read.delim(file.path(scale, "young_perm.tsv"))
profiles <- read.delim(file.path(scale, "all_gene_estimates.tsv"))
pooled <- read.delim(file.path(scale, "gene_stratified.tsv"))
within_batch <- read.delim(file.path(scale, "gene_permutation_summary.tsv"))
offsets <- read.delim(file.path(scale, "p99_alternatives.tsv"))
models <- read.delim(file.path(young, "lab_counts_run_term.tsv"))

# 94q32.1  Divide the P13 upper endpoint by each named adult effect
# The September reference used in selection, the separate April pair,
# and the July held-out estimate have different roles. The historical
# July calculation also crosses site sets. Retain a same-panel version.
bound <- function(early, adult, assay_scale, run_name) {
  p13 <- filter(effects, site_set == early, scale == assay_scale, run == "P13")
  adults <- filter(effects, site_set == adult, scale == assay_scale, run == run_name)
  stopifnot(nrow(p13) == 1L, nrow(adults) == 1L, adults$effect > 0)
  data.frame(scale = assay_scale, P13_sites = early, n_P13 = p13$n_sites,
    adult_sites = adult, n_adult = adults$n_sites, adult = run_name, P13_upper = p13$rep_hi,
    adult_estimate = adults$effect, upper_fraction = p13$rep_hi / adults$effect)
}
bounds <- bind_rows(bound("lab_up", "lab_up", "lib", "a250917"),
                    bound("lab_up", "lab_up", "lib", "a260404"),
                    bound("lab_up", "ho_up", "lib", "a250724"),
                    bound("ho_up", "ho_up", "lib", "a250724"),
                    bound("lab_up", "lab_up", "rel", "a250917"))
print(bounds)
write_precise(bounds, file.path(out, "GST_bounds.tsv"))

# 94q32.2  The two P12 estimates use different site sets and statistics
# With two controls and two mutants, six distinct relabelings give
# a minimum one-sided p of 1/6. The combined test permutes within batch.
lab <- effects %>% filter(site_set == "lab_up", scale == "lib", run %in% c("P12", "P13")) %>%
   transmute(run, n_sites, n_ctrl, n_mut, effect, rep_lo, rep_hi,
             allocations = choose(n_ctrl + n_mut, n_ctrl), minimum_p = 1 / allocations)
enrichment <- window %>% filter(grepl("^E_[A-D]_up$", statistic)) %>%
   group_by(test) %>% summarise(sets = n(), low = min(observed), high = max(observed),
       assignments = first(n_assignments), p_low = min(p_one_sided), p_high = max(p_one_sided),
       .groups = "drop")
stopifnot(prod(lab$allocations) == enrichment$assignments[enrichment$test == "young_P12xP13_stratified"])
print(lab)
print(enrichment)
write_precise(lab, file.path(out, "GST_laboratory_sites.tsv"))
write_precise(enrichment, file.path(out, "GST_held_windows.tsv"))
calls <- filter(models, model %in% c("lab counts, ~cond (lab design)", "lab counts, ~run + cond")) %>%
  transmute(model, calls, up, down, shared_with_lab, gained_calls = calls - shared_with_lab,
            lost_calls = lab_calls - shared_with_lab)
print(calls)
write_precise(calls, file.path(out, "GST_run_term.tsv"))

# 94q32.3  Quantify attenuation of the absolute median in the same units
# The verifier used the exact gene width for the plotted baseline. The
# first audit averaged all touched 50 bp bins. Both round to −0.319.
# Compare them with the verifier's same read-share measure, then restore
# the last gene base. These are comparisons of medians across eligible
# genes. A gene with zero in either group drops out of that log ratio.
pooled_tracks <- profiles %>%
  filter(kind %in% c("pooled_bigwig", "bigwig_pooled_MeCP2Ctrl_Mut")) %>%
  transmute(endpoint, baseline = if_else(kind == "pooled_bigwig", "touched bins", "exact width"),
            baseline_n = n_genes, lab = median, lab_percent_negative = 100 * frac_negative)
compared <- profiles %>%
  filter(kind == "share_reads_bedcov", pool %in% c("8v8_all_adult", "7v7_diffbind14")) %>%
  select(endpoint, pool, share_n = n_genes, read_share = median)
stopifnot(nrow(pooled_tracks) == 4L, nrow(compared) == 4L)
rescaling <- inner_join(pooled_tracks, compared, by = "endpoint", relationship = "many-to-many") %>%
  mutate(percent_attenuation = 100 * (1 - abs(read_share / lab)))
# The text used −0.319, −0.117 and −0.100 in its explanation. Keep a
# second row of arithmetic based on those displays, without replacing
# the measurements in the first calculation.
display <- data.frame(pool = c("8v8_all_adult", "7v7_diffbind14"), displayed_lab = -.319,
                      displayed_share = c(-.117, -.100))
rescaling <- left_join(rescaling, display, by = "pool", relationship = "many-to-one") %>%
  mutate(displayed_attenuation = 100 * (1 - abs(displayed_share / displayed_lab)))
print(rescaling)

# 94q32.4  A lower median in each batch need not separate its libraries
# Test by exchanging genotype labels within a batch. The single April
# pair contributes two assignments to the pooled comparison.
by_batch <- profiles %>% filter(endpoint == "original", pool %in% c("250724", "250917", "260404"),
                                kind %in% c("share", "share_reads_bedcov", "bigwig_norm", "rnorm")) %>%
  select(kind, pool, n_genes, median, frac_negative)
print(by_batch)
single <- within_batch %>% filter(endpoint == "original") %>%
  transmute(test = as.character(batch), observed, n_assignments,
            p_one_sided = n_le_observed / n_assignments,
            p_two_sided = n_abs_ge_observed / n_assignments)
combined <- pooled %>% filter(endpoint == "original", statistic == "S_pool") %>%
  transmute(test = "pooled", observed, n_assignments, p_one_sided, p_two_sided)
stopifnot(prod(single$n_assignments) * 2L == combined$n_assignments)
permutations <- bind_rows(single, combined)
print(permutations)
write_precise(rescaling, file.path(out, "GST_attenuation.tsv"))
write_precise(by_batch, file.path(out, "GST_by_batch.tsv"))
write_precise(permutations, file.path(out, "GST_gene_tests.tsv"))

# 94q32.5  How much of the percentile offset disappears after masking gains?
# The total-signal measure and the mean log2 factor give different
# denominators. The reported 39% and 57% use the change in total signal.
lab_offset <- filter(offsets, variant == "lab_rule") %>%
  select(batch, complete = imposed_offset_log2, geometric = offset_imposed_log2)
reduced <- filter(offsets, variant == "minus_UP_windows") %>%
  select(batch, excluded = imposed_offset_log2, geometric_excluded = offset_imposed_log2)
loss <- inner_join(lab_offset, reduced, by = "batch", relationship = "one-to-one") %>%
  mutate(total_percent = 100 * (1 - excluded / complete),
         geometric_percent = 100 * (1 - geometric_excluded / geometric))
print(loss)
write_precise(loss, file.path(out, "GST_offset_share.tsv"))
cat("Saved the GST age and scale comparisons in", out, "\n")
