# 94_claims/section_94q33_methylation_denominators.R
# Which reported methylation percentages depend on the tested or significant population?
# Unit    A tested interval, peak or ontology term under one specified comparison
# Inputs  65m and 65p autosomal, sex, ontology, quadrant and peak analyses
# Outputs 94_claims/tables/final/ with mark-specific supports, direction rates and odds
# From research/R run   Rscript 94_claims/section_94q33_methylation_denominators.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
context <- "65_methylation_context/tables"
panel <- "65_methylation_panels/tables"
lab <- read.delim(file.path(context, "context_calls.tsv"))
models <- read.delim(file.path(context, "model_support.tsv"))
extract <- read.delim(file.path(context, "extract_sex.tsv"))
islands <- read.delim(file.path(context, "island_sex.tsv"))
calibration <- read.delim(file.path(context, "sex_calibration.tsv"))
island_hits <- read.delim(file.path(context, "cgi_sex_limma_hits.tsv"))
go <- read.delim(file.path(context, "go_summary.tsv"))
direction <- read.delim(file.path(panel, "gene_directions.tsv"), check.names = FALSE)
quadrants <- read.delim(file.path(panel, "gene_quadrants.tsv"), check.names = FALSE)
states <- read.delim(file.path(panel, "peak_state_rates.tsv"))

# 94q33.1  Use the same denominator for the binomial and pool-aware models
# A region can have no fitted coefficient. Show both the eligible and
# fitted counts, and retain all tested regions in the reported fraction.
support <- models %>% filter(mark == "mc", chrom_class == "auto", method == "edgeR") %>%
   # The model table calls the island annotation cgi.
   mutate(context = if_else(context == "cgi", "islands", context)) %>%
   select(context, eligible, fit, up, down) %>%
   left_join(filter(lab, mark == "mc") %>% select(context, rows_auto, sig_auto_reBH),
             by = "context", relationship = "one-to-one") %>%
   mutate(pool_calls = up + down, lab_percent = 100 * sig_auto_reBH / rows_auto,
          pool_percent = 100 * pool_calls / eligible)
mismatch <- filter(support, is.na(rows_auto) | eligible != rows_auto)
if (nrow(mismatch)) {
  print(mismatch)
  stop("Check context names and autosomal membership")
}
print(support)
expected <- read.delim(file.path(context, "observed_expected.tsv")) %>%
  filter(mark == "mc", outcome == "lab_call") %>%
  transmute(context, model, observed, expected, observed_over_expected = observed / expected)
print(filter(expected, context %in% c("shores", "cgi", "tss")))
write_precise(support, file.path(out, "DNA_context.tsv"))
write_precise(expected, file.path(out, "DNA_information.tsv"))

# 94q33.2  Compare sex assignments with the same artificial contrasts
# First recover the 13–45 range. The smaller number comes from
# the main-effect fit on variable islands. The larger comes from
# fits including interaction terms, with each interaction as a null.
initial <- calibration %>% filter(context == "cgi", chrom_class == "auto", mark == "mc")
first_range <- data.frame(
  main_effect = sum(island_hits$q < .05),
  main_all_islands = sum(island_hits$q_all < .05),
  sex_low = min(initial$calls[initial$tested == "S"]),
  sex_high = max(initial$calls[initial$tested == "S"]),
  null_low = min(initial$calls[initial$tested != "S"]),
  null_high = max(initial$calls[initial$tested != "S"]))
print(first_range)
write_precise(first_range, file.path(out, "DNA_initial_islands.tsv"))

# The verifier used older extracted fractions and a total-depth
# recount on islands and TSS. Compare its results with a separate
# recount using classified calls. Do not pool tests across features.
sex <- bind_rows(extract %>% transmute(context, mark, depth = "extract", pseudo, S_calls, X_calls),
                 islands %>% select(context, mark, depth, pseudo, S_calls, X_calls)) %>%
   filter(mark == "mc", context %in% c("genes", "islands", "tss"))
sex_range <- bind_rows(verifier = filter(sex, depth != "classified"),
                       classified = filter(sex, depth != "total"), .id = "recount") %>%
   group_by(recount, context) %>%
   summarise(fits = n(), sex_low = min(S_calls), sex_high = max(S_calls),
             null_low = min(X_calls), null_high = max(X_calls), .groups = "drop")
print(sex_range)
write_precise(sex, file.path(out, "DNA_sex_fits.tsv"))
write_precise(sex_range, file.path(out, "DNA_sex_ranges.tsv"))

# 94q33.3  Vary the reference universe for the same gene ontology list
compare <- go %>% filter(analysis %in% c("lab_default", "lab_tested"))
stopifnot(n_distinct(compare$entries) == 1L, nrow(compare) == 2L)
ratio <- with(compare, calls[analysis == "lab_default"] / calls[analysis == "lab_tested"])
print(compare)
cat("Ratio of reported ontology term counts", ratio, "\n")
write_precise(data.frame(compare, default_over_tested = ratio), file.path(out, "ontology_universes.tsv"))

# 94q33.4  Separate the magnitude among significant genes from the overall magnitude
means <- data.frame(mark = direction$mark, all_tested = direction$n_tested, significant = direction$n_sig,
   selected_mean_pp = direction[["sig_mean_pp (07 subtitle)"]], all_mean_pp = direction$all_mean_pp)
q4 <- data.frame(population = quadrants$population, tested = quadrants$n,
                 positive_mc_negative_hmc = quadrants[["n_Q4 mC up/hmC down"]]) %>%
      mutate(percentage = 100 * positive_mc_negative_hmc / tested)
print(means)
print(q4)
write_precise(means, file.path(out, "DNA_selected_means.tsv"))
write_precise(q4, file.path(out, "DNA_quadrants.tsv"))

# 94q33.5  Enrichment is not a statement of exclusivity
# The ALL row is already a sum. Remove it before summing the seven
# classes into broad Polycomb-like and remaining states.
aggregate <- filter(states, chromatin_state == "ALL")
broad <- c("Repressed_Promoter", "Polycomb", "Bivalent_Promoter")
observed <- states %>% filter(chromatin_state != "ALL") %>%
  group_by(polycomb = chromatin_state %in% broad) %>%
  summarise(across(c(n_tested_peaks, n_up, n_down, n_below_threshold), sum), .groups = "drop")
stopifnot(sum(observed$n_tested_peaks) == aggregate$n_tested_peaks)
tab <- observed %>% arrange(desc(polycomb))
odds_down <- tab$n_down[1] / tab$n_down[2]
odds_other <- tab$n_below_threshold[1] / tab$n_below_threshold[2]
odds_up <- tab$n_up[1] / tab$n_up[2]
association <- data.frame(up = sum(tab$n_up), down = sum(tab$n_down),
   down_marked = tab$n_down[1], down_unmarked_or_other = tab$n_down[2],
   percent_outside = 100 * tab$n_down[2] / sum(tab$n_down),
   OR_vs_below = odds_down / odds_other, OR_vs_up = odds_down / odds_up)
print(association)
write_precise(tab, file.path(out, "GST_peak_classes.tsv"))
write_precise(association, file.path(out, "GST_peak_odds.tsv"))
cat("Saved the denominator comparisons in", out, "\n")
