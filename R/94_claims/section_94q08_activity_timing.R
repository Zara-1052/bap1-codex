# 94_claims/section_94q08_activity_timing.R
# How much of the adult H2AK119ub and H3K27ac response is already visible at P12?
# Unit    A held-out date split, an activity decile, or a summit distance band
# Inputs  94q06 panel D, both 22g fragment releases, 22i length-stratified summit estimates
# Outputs 94_claims/tables/numbers/ with early fractions and seven historical checks
# From research/R run   Rscript 94_claims/section_94q08_activity_timing.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/claim_values.R")
out <- "94_claims/tables/numbers"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
old <- read.delim("22_ubiquitin/tables/historical/temporal/heldout_summary.tsv")
restored <- read.delim("22_ubiquitin/tables/temporal/heldout_summary.tsv")
panel <- read.delim("94_claims/tables/activity/endpoints.tsv") %>% filter(version == "original")
zone <- read.delim("22_ubiquitin/tables/temporal/summit_zone_effects.tsv")

# 94q08.1  Distinguish the top decile from the most negative decile
published <- filter(panel, variant == "published")
held <- filter(panel, variant == "excl_level_date")
print(published)
claims <- list()
claims$ub <- claim_values("panelD_ub", c("decile 1", "decile 10"), c(.08, .46),
  c(published$low, published$high), c(held$low, held$high), change = "omit shared date only in affected split")
claims$ac <- claim_values("panelD_ac", c("decile 1", "decile 10"), c(-.12, -.42),
  c(published$ac_low, published$ac_high))

# 94q08.2  Keep the original date split and restore both read-1 orientations
# Use a ratio of averages. The mean number of selected elements is not
# an integer because the 36 selections do not contain identical sets.
canonical <- function(d) {
  x <- filter(d, group == "canonical_ubUp_acDown")
  stopifnot(!anyDuplicated(x$quantity))
  x <- as.data.frame(x)
  rownames(x) <- x$quantity
  data.frame(elements = x["n", "mean"], p12_ub = x["p12_ub", "mean"],
    adult_ub = x["adult_ub_heldout", "mean"], p12_ac = x["p12_ac", "mean"],
    adult_ac = x["adult_ac_heldout", "mean"], ub_low = x["p12_ub", "min"],
    ub_high = x["p12_ub", "max"], ac_high = x["p12_ac", "max"], ac_low = x["p12_ac", "min"],
    adult_ub_low = x["adult_ub_heldout", "min"], adult_ub_high = x["adult_ub_heldout", "max"],
    adult_ac_high = x["adult_ac_heldout", "max"], adult_ac_low = x["adult_ac_heldout", "min"]) %>%
    mutate(percent_ub = 100 * p12_ub / adult_ub, percent_ac = 100 * p12_ac / adult_ac)
}
timing <- bind_rows(earlier = canonical(old), both = canonical(restored), .id = "version")
print(select(timing, version, elements, p12_ub, adult_ub, percent_ub, p12_ac, adult_ac, percent_ac))
write_precise(timing, file.path(out, "timing_by_version.tsv"))
early <- c("ub_low", "ub_high", "ac_high", "ac_low")
late <- paste0("adult_", early)
fractions <- c("percent_ub", "percent_ac")
claims$p12 <- claim_values("p12_canonical_ranges", early, c(.42, .48, -.38, -.45),
  as.numeric(timing[1, early]), as.numeric(timing[2, early]), change = "both read-1 orientations")
claims$adult <- claim_values("adult_canonical_ranges", late, c(.83, 1.13, -1.02, -1.59),
  as.numeric(timing[1, late]), as.numeric(timing[2, late]))
claims$fractions <- claim_values("p12_fractions", fractions, c(46, 33),
  as.numeric(timing[1, fractions]), as.numeric(timing[2, fractions]), 0,
  "percent of adult contrast", "both read-1 orientations")
claims$elements <- claim_values("n_canonical", "mean panel size", 3650, timing$elements[1],
   digits = -1, unit = "elements")

# 94q08.3  Was the signal confined to one or two kilobases?
# Compare the next band before interpreting the maximum as an endpoint.
ub <- filter(zone, mark == "ub", len == "mono")
order <- c("center", "flank", "mid", "far")
values <- ub$log2_mut_ctrl_mean[match(order, ub$zone)]
print(ub)
claims$profile <- claim_values("summit_profile", order, rep(NA_real_, 4), values,
    digits = 3, wording = if (order[which.max(values)] == "mid" && values[4] > 0) "PARTLY" else "CHECK")
write_precise(bind_rows(claims), file.path(out, "activity.tsv"))
cat("Saved activity and timing comparisons in", out, "\n")
