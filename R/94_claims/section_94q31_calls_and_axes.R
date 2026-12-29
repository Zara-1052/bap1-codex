# 94_claims/section_94q31_calls_and_axes.R
# How does the choice of counting unit, feature width or PCA subset change the claim?
# Unit    A peak, model or principal axis in the assay generating the published comparison
# Inputs  25 RING1B, 29 ChromHMM and Parmar, 64 ATAC, 65 histone releases
# Outputs 94_claims/tables/final/ with paired run, reference and call comparisons
# From research/R run   Rscript 94_claims/section_94q31_calls_and_axes.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ring <- "25_ring1b/tables"
early <- "65_histones/01_runs"
atac <- "64_atac/read_models/reported"
states <- "29_chromhmm/tables"
parmar <- "29_parmar_method/tables/fits"

# 94q31.1  A response at peaks carrying a summit differs from its centering reference
# Follow the four contrasts at RING1B peaks containing H2AK119ub gain
# summits. Distinguish that mean from an additional subtraction of peaks
# with a summit from a tested but unchanged H2AK119ub interval.
targets <- read.delim(file.path(ring, "support/independent_sites.tsv")) %>%
  filter(counts == "frag_dedup", startsWith(contrast, "p")) %>%
  select(version, contrast, n_gain, mean_gain, n_other, mean_other, gain_minus_other)
print(targets)
write_precise(targets, file.path(out, "RING1B_centres.tsv"))
# Comparing three pairs alone changes both the depth and duplicate choices.
# Preserve the two close RLE reconstructions and the actual both-mate release.
direct <- read.delim(file.path(ring, "models/direct_summary.tsv")) %>%
   filter(design == "3rep_labelled", norm %in% c("lib", "rle"), counts %in% c("frag_all", "frag_dedup"))
first <- read.delim(file.path(ring, "models/refit_calls.tsv")) %>%
   filter(design == "3rep_labelled", counts == "frag")
both <- read.delim(file.path(ring, "models/changes.tsv")) %>%
   filter(change == "both_mates_parametric_to_local") %>%
   transmute(counts = "both mates", design = "3rep_labelled", norm = "lib", up = new_up, down = new_down)
ring_calls <- bind_rows(lab = both, earlier_fit = first, direct = direct, .id = "route") %>%
   select(route, counts, design, norm, up, down) %>% mutate(loss_excess = down - up)
print(ring_calls)
write_precise(ring_calls, file.path(out, "RING1B_calls.tsv"))

# 94q31.2  Count full peak and summit-window decisions separately
releases <- read.delim(file.path(early, "tables/v_counts.tsv"))
full <- releases %>% filter(table %in% c("adult_me3_full", "p12_me3_full_261031")) %>%
  transmute(table, n, up, down, downward_ratio = down / up)
print(full)
write_precise(full, file.path(out, "full_H3K27me3.tsv"))
widths <- read.delim("64_atac/tables/summit_widths.tsv") %>%
   mutate(merged_percentage = 100 * merged / rows)
entire <- read.delim("64_atac/tables/runs.tsv") %>% filter(run == "full") %>%
  transmute(run, rows, up, down, down_percent = 100 * down / rows)
print(widths)
print(entire)
write_precise(widths, file.path(out, "ATAC_summits.tsv"))
write_precise(entire, file.path(out, "ATAC_full.tsv"))
# Actual read counts differ from doubling every fragment, so assess each
# library size and interval universe before quoting an inflation percentage.
counts <- read.delim(file.path(atac, "by_unit.tsv")) %>%
  select(libsize, counts, regions, sig) %>% tidyr::pivot_wider(names_from = counts, values_from = sig) %>%
  mutate(extra_percent = 100 * (reads / frags - 1))
doubled <- read.delim(file.path(atac, "doubling.tsv")) %>%
  select(area, unit, sig) %>% tidyr::pivot_wider(names_from = unit, values_from = sig) %>%
  mutate(extra_percent = 100 * (twice / frags - 1))
print(counts)
print(doubled)
write_precise(counts, file.path(out, "ATAC_units.tsv"))
write_precise(doubled, file.path(out, "ATAC_doubling.tsv"))

# 94q31.3  Which component distinguishes the samples without outcome selection?
# Within each analysis, compare association with genotype before and after
# restricting to previously called peaks. Keep date association on the same axes.
principal <- read.delim("65_histones/02_crossmark/tables/pca_summary.tsv") %>%
  filter(coordinate == "lab", method == "floor", pc %in% 1:2) %>%
  group_by(analysis, subset) %>% mutate(stronger_axis = abs_r_genotype == max(abs_r_genotype)) %>% ungroup()
p12 <- read.delim(file.path(early, "partitions/pca_p12_marks.tsv")) %>%
  transmute(mark, sites, n_regions, PC1_genotype_sep, PC2_genotype_sep, PC1_collection_sep,
            PC2_collection_sep, genotype_axis = if_else(PC1_genotype_sep > PC2_genotype_sep, 1L, 2L))
print(filter(principal, stronger_axis))
print(p12)
write_precise(principal, file.path(out, "cross_mark_PCA.tsv"))
write_precise(p12, file.path(out, "P12_PCA.tsv"))

# 94q31.4  Test the plotted bivalent-state windows and their underlying segments
# The two intervals have different widths. Record which date-level
# changes are negative under equal readable totals for each geometry.
panels <- read.delim(file.path(states, "tracks/state_genotype_scale.tsv")) %>%
  filter(panel %in% c("1I", "1L", "2C", "4J", "4E", "4F")) %>%
  select(panel, mark, region, lab_pooled, depth_pooled, n_dates, depth_dates_negative) %>%
  mutate(sign_changed = sign(lab_pooled) != sign(depth_pooled))
tss <- read.delim(file.path(states, "promoters/tss_location.tsv")) %>%
  filter(tss_set == "protein_coding", state == "S3_bivalent") %>%
  mutate(percent_of_segments = 100 * segments_within_1kb / segments)
print(filter(panels, panel == "1L"))
print(tss)
write_precise(panels, file.path(out, "state_scale.tsv"))
write_precise(tss, file.path(out, "bivalent_promoters.tsv"))

# 94q31.5  Count significant gains and losses on the inferred 1J and 1M panels
# The original notebooks are missing. Treat the tested regions as a
# reconstruction. The sweep brackets a crossover at its grid resolution.
fits <- read.delim(file.path(parmar, "call_summary.tsv")) %>%
  filter(scale %in% c("percentile (lab tracks)", "depth (equal track total)")) %>%
  select(regions, scale, n_tested, down_adjP05, up_adjP05, median_FC_ratio_of_means)
sweep <- read.delim(file.path(parmar, "global_ratio_sweep.tsv")) %>%
  mutate(offset = as.numeric(sub(" on mutants", "", sub("^depth x 2\\^", "", scale))),
         losses_larger = down_adjP05 > up_adjP05, gains_larger = up_adjP05 > down_adjP05)
stopifnot(!anyNA(sweep$offset))
crossing <- sweep %>% group_by(regions) %>%
  summarise(last_more_down = max(offset[losses_larger]), first_more_up = min(offset[gains_larger]),
           low_ratio = 2^last_more_down, high_ratio = 2^first_more_up, .groups = "drop")
print(fits)
print(crossing)
write_precise(fits, file.path(out, "inferred_regions.tsv"))
write_precise(crossing, file.path(out, "crossover.tsv"))
cat("Saved model and principal-axis comparisons in", out, "\n")
