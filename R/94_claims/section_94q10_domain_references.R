# 94_claims/section_94q10_domain_references.R
# Can changing only the reference alter the inferred H2AK119ub shift in Polycomb domains?
# Unit    A within-date log2 difference between domains and one reference group
# Inputs  22e,f date changes, 24j matching, 25h adjustment, 26 background and IgG, 27 ESC
# Outputs 94_claims/tables/numbers/ with distance and density comparisons and the IgG bound
# From research/R run   Rscript 94_claims/section_94q10_domain_references.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/claim_values.R")
out <- "94_claims/tables/numbers"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ub <- "22_ubiquitin/tables"
dates <- read.delim(file.path(ub, "historical/date_effects.tsv")) %>% filter(mark == "H2AK119ubLate")
compartment <- read.delim(file.path(ub, "compartment/matched_contrasts.tsv"))
density <- read.delim("24_scale/tables/heldout/summary.tsv")
new_density <- read.delim("23_peak_coordinates/tables/24_scale/heldout/summary.tsv")
igg <- read.delim("26_background/tables/igg/igg_class_shares.tsv")
masked <- read.delim("26_igg/tables/classes/class_shares.tsv")
pure <- read.delim("26_background/tables/pure/background_reference.tsv")
adjusted <- read.delim("25_assays/tables/pairs/key_numbers.tsv")
esc <- read.delim("27_esc/tables/composition/nonvector/contrasts.tsv")
claims <- list()

# 94q10.1  Subtract the quiet reference within each collection
# Combining genic and intergenic quiet bins can give nearly zero contrast
# even though these two backgrounds shift in opposite directions relative to domains.
direct <- dates %>% transmute(date, all = me3_only - quiet, intergenic = me3_only - quiet_inter,
                              genic = me3_only - quiet_genic)
print(direct)
write_precise(direct, file.path(out, "domain_by_date.tsv"))
claims$all <- claim_values("comparator_all_unmarked", "all", -.001, mean(direct$all), digits = 3)
claims$split <- claim_values("comparators_inter_genic", c("intergenic", "genic"), c(-.04, .05),
                            c(mean(direct$intergenic), mean(direct$genic)))
matched <- filter(compartment, focal == "me3_only", mark == "ub", age == "adult")
arms <- c("A(q3-4)", "B(q0-1)")
claims$matched <- claim_values("comparator_matched", arms, c(-.15, .21), matched$mean[match(arms, matched$pc)])

# 94q10.2  Keep a split range distinct from a range of decile means
# The original three deciles counted coverage per fragment. The later
# comparison used midpoint density, varying both the exclusion rule and
# the unit of area. Keep deciles with all six splits for the latter.
old <- filter(density, scale == "fragcount", density == "per_bin",
              comparison == "me3_all vs quiet_strict5", decile %in% 4:6)
eligible <- function(x) filter(x, scale == "midpoint",
  comparison %in% c("me3_all vs quiet_strict5", "me3_all vs quiet_heldout_mutpeaks"),
  n_splits == 6L, decile %in% 4:7)
revised <- eligible(new_density)
supported <- filter(revised, density == "per_readable_bp",
                    comparison == "me3_all vs quiet_heldout_mutpeaks", decile %in% 4:6)
stopifnot(nrow(supported) == 3L, nrow(old) == 3L)
print(select(revised, density, comparison, decile, diff))
write_precise(bind_rows(initial = old, reviewed = eligible(density), workbook = revised, .id = "version"),
              file.path(out, "density_comparisons.tsv"))
claims$density <- claim_values("comparator_density", c("maximum", "minimum"), c(-.33, -.38),
  c(max(old$diff), min(old$diff)), c(max(revised$diff), min(revised$diff)),
  change = "supported midpoint deciles, two area and exclusion rules")
density_points <- data.frame(version = c("initial", "workbook"), low = c(min(old$diff_min), min(revised$diff)),
  point = c(mean(old$diff), mean(supported$diff)), high = c(max(old$diff_max), max(revised$diff)))
print(density_points)
write_precise(density_points, file.path(out, "density_range.tsv"))

# 94q10.3  Compare IgG score distribution with the fraction of territory
# The earlier range merged both quiet groups. Show the effect of separating
# them before and after the blacklist and Cre exclusions.
quiet <- filter(igg, class == "quiet")
claims$territory <- claim_values("unmarked_share_territory", c("control ub", "territory"), c(49, 70),
   100 * c(quiet$ub_ctrl, quiet$territory), digits = 0, unit = "percent")
claims$IgG <- claim_values("igg_quiet_share", "quiet", 69, 100 * quiet$IgG_ctrl,
                          digits = 0, unit = "percent")
original <- filter(igg, !class %in% c("quiet_inter", "quiet_genic"))
variants <- masked %>% filter(startsWith(track, "IgG")) %>%
  group_by(track, variant) %>% summarise(low = min(enrichment), high = max(enrichment), .groups = "drop")
current <- filter(variants, track == "IgGnegCtrl1", variant == "no_blacklist_cre")
claims$enrichment <- claim_values("igg_enrich_range", c("minimum", "maximum"), c(.95, 1.37),
   range(original$IgG_ctrl_enrich), c(current$low, current$high), unit = "fold over territory",
   change = "exclude artifacts and Cre, separate the two quiet groups")
print(variants)
write_precise(variants, file.path(out, "IgG_enrichment.tsv"))
claims$pure <- claim_values("pure_background", "domain signal per background read", -.004,
   with(pure, log2(domain_signal_per_background_read[genotype == "mut"] /
                   domain_signal_per_background_read[genotype == "ctrl"])), digits = 3)

# 94q10.4  How far can the same background fraction be increased?
# A signal share must stay nonnegative in every disjoint class for both
# genotypes. The smaller of the two limits sets the feasible upper bound.
limits <- igg %>% filter(class != "quiet") %>%
  transmute(class, control = ub_ctrl / IgG_ctrl, mutant = ub_mut / IgG_ctrl)
bound <- min(limits$control, limits$mutant)
print(limits)
# The verifier approached this limit from below. The endpoint itself is
# also defined for the combined quiet class since genic signal remains.
sweep_at <- function(b) {
  control <- (igg$ub_ctrl - b * igg$IgG_ctrl) / (1 - b)
  mutant <- (igg$ub_mut - b * igg$IgG_ctrl) / (1 - b)
  names(control) <- names(mutant) <- igg$class
  if (min(control, mutant) < -1e-14) stop("A corrected class is negative at ", b)
  parts <- c("quiet_inter", "quiet_genic")
  domain_change <- log2(mutant["me3_only"] / control["me3_only"])
  quiet_change <- log2(sum(mutant[parts]) / sum(control[parts]))
  data.frame(b, domains = unname(domain_change), quiet = quiet_change,
             difference = unname(domain_change - quiet_change),
             intergenic_mutant = unname(mutant["quiet_inter"]), genic_mutant = unname(mutant["quiet_genic"]))
}
grid <- c(0, .5, .55, .6, .605, .607, bound - 1e-9, bound)
sensitivity <- bind_rows(lapply(grid, sweep_at))
print(sensitivity)
write_precise(limits, file.path(out, "IgG_bounds.tsv"))
write_precise(sensitivity, file.path(out, "IgG_sweep.tsv"))
# The negative endpoint is from a different model. Its genotypes can
# have different signal fractions. Do not treat this as a common interval.
scaled <- adjusted %>% filter(cohort == "all", release == "reported", assay == "H2AK119ub_adult_reference",
                              route == "pairs", quantity == "adj_me3_only")
claims$range <- claim_values("signal_pool_range", c("genotype-specific", "equal fraction"),
  c(-.57, .44), c(published_digits(scaled$mean, 4), sensitivity$difference[sensitivity$b == .5]),
  c(scaled$mean, tail(sensitivity$difference, 1)), change = "extend equal fraction to mutant bound")
esc_reference <- filter(esc, mark == "ub", mode == "all", mask == "esc", contrast == "me3_only-quiet")
claims$esc <- claim_values("esc_ub_contrast", "ESC pair mean", -.44, mean(esc_reference$estimate))
write_precise(bind_rows(claims), file.path(out, "references.tsv"))
cat("Saved", length(claims), "reference comparisons in", out, "\n")
