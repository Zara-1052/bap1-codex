# 94_claims/section_94q26_reference_limits.R
# Does changing the comparison group overturn the apparent lack of a domain-specific shift?
# Unit    A class effect, paired date, control-defined compartment or assay comparison
# Inputs  22, 25, 26 and 27 estimates, 92e4 Cre-area masks and 94q10 references
# Outputs 94_claims/tables/final/ with control, eligibility, PC1 and uncertainty checks
# From research/R run   Rscript 94_claims/section_94q26_reference_limits.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ub <- "22_ubiquitin/tables"
assay <- "25_assays/tables"
region <- "92_provenance/tables/compartment"
pc <- "26_background/tables/compartment"
old <- read.delim(file.path(ub, "historical/compartment/matched_contrasts.tsv"))
full <- read.delim(file.path(ub, "compartment/matched_contrasts.tsv"))
ring <- read.delim(file.path(assay, "ring/matched_cohorts.tsv"))
omitted <- read.delim(file.path(ub, "leave_ctrl3_out.tsv"))
masked <- read.delim(file.path(region, "cre_class_effects.tsv"))
intervals <- read.delim(file.path(assay, "uncertainty/intervals.tsv"))
esc <- read.delim("27_esc/tables/composition/nonvector/contrasts.tsv")

# 94q26.1  Hold out the controls used to nominate the elements
# "Neither" is the matched-contrast reference here. Development uses
# the change from P12 control to adult control. Genotype changes do not
# enter the measured response but do determine which elements are tested.
timing <- read.delim(file.path(assay, "revisions/heldout_summary_compare.tsv")) %>%
  filter(group %in% c("canonical_ubUp_acDown", "neither"), quantity %in% c("ctrl_dev_ac", "ctrl_dev_ub")) %>%
  select(group, quantity, mean_old, mean_new, mean_change)
print(timing)
write_precise(timing, file.path(out, "development_controls.tsv"))

# 94q26.2  The omitted control and the Cre interval mask are different tests
# The library omission changes date weighting within the July collection.
# The interval mask changes each library's numerator and denominator.
print(omitted %>% filter(class %in% c("me3_minus_quiet", "active")))
cre <- masked %>% filter(date == "mean_over_dates") %>% select(-date) %>%
  tidyr::pivot_longer(-version, names_to = "class", values_to = "value") %>%
  tidyr::pivot_wider(names_from = version, values_from = value) %>% mutate(change = nocre - orig)
territory <- read.delim(file.path(region, "cre_area_summary.tsv"))
far <- read.delim(file.path(region, "cre_summary.tsv")) %>%
  filter(mark == "ub", age == "adult", table == "quiet_by_dist", dist == ">500kb")
sensitivity <- data.frame(max_Ctrl3 = max(abs(omitted$difference)),
  max_cre = max(abs(cre$change)), quiet_cre_Mb = territory$quiet_mb[territory$cre == 1],
  distal_with = far$mean[far$version == "with_cre"], distal_without = far$mean[far$version == "no_cre"])
print(sensitivity)
write_precise(cre, file.path(out, "Cre_membership.tsv"))
write_precise(sensitivity, file.path(out, "exclusion_sizes.tsv"))

# 94q26.3  Compare a matched domain with its quiet reference
# The half-pair files and the rebuilt full files use the same primary
# RING1B subset. Pooling in the earlier run answers another question.
me3 <- bind_rows(halfpair = old, fullpair = full, .id = "version") %>%
  filter(mark == "me3", age == "P12", focal == "me3_only", pc == "all") %>%
  mutate(pairs = "all dates")
paired <- filter(ring, pc == "all", focal == "me3_only")
measurements <- bind_rows(me3, paired) %>% select(mark, version, pairs, mean, n_units, n_neg)
print(measurements)
write_precise(measurements, file.path(out, "matched_domains.tsv"))

# 94q26.4  Which compartment definition produced the low end of the B range?
# Quintiles omit the middle fifth. Splitting at the PC1 sign moves
# additional loci into both sides. Retain each variation of area and weight.
original <- read.delim(file.path(pc, "grid/specification_means.tsv")) %>%
   filter(assay == "ub_adult", conversion == "full", side %in% c("B", "B_sign"))
recheck <- read.delim(file.path(pc, "verification/b_means.tsv")) %>%
   filter(assay == "ub_adult", side == "B")
by_sign <- read.delim(file.path(pc, "verification/f2_qsign_means.tsv")) %>%
   filter(assay == "ub_adult", side == "B_sign")
choices <- bind_rows(initial = original, followup = bind_rows(recheck, by_sign), .id = "check")
ranges <- choices %>% group_by(check, side) %>%
  summarise(variants = n(), low = min(mean), high = max(mean), .groups = "drop")
print(ranges)
write_precise(choices, file.path(out, "B_comparisons.tsv"))
write_precise(ranges, file.path(out, "B_ranges.tsv"))

# 94q26.5  Interpret the 27% fraction using the library interval
# The absolute lower limit divided by an external loss is a bound on
# a depletion of the same sign. It says nothing about a positive gain.
# Report the effect of using printed vs unrounded ESC pair effects.
benchmark <- filter(esc, mark == "ub", mode == "all", mask == "esc", contrast == "me3_only-quiet")
stopifnot(nrow(benchmark) == 2L, all(benchmark$estimate < 0))
uncertainty <- intervals %>%
  filter(model %in% c("date-level t", "library OLS"),
         (startsWith(source, "primary ") & subset == "all 12") |
           (quantity == "H3K27me3 adult domain share" & subset == "all 8")) %>%
  transmute(quantity, model, est, lo, hi, df,
   printed_ESC = if_else(startsWith(quantity, "H2"), mean(round(benchmark$estimate, 3)), NA_real_),
   full_ESC = if_else(startsWith(quantity, "H2"), mean(benchmark$estimate), NA_real_),
   fraction_printed = lo / printed_ESC, fraction_full = lo / full_ESC)
print(uncertainty)
write_precise(uncertainty, file.path(out, "interval_scope.tsv"))
cat("Saved the control, reference and uncertainty comparisons in", out, "\n")
