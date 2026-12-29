# 94_claims/section_94q09_polycomb_pairs.R
# Which conclusions about H3K27me3, RING1B and Hox survive the revised pair and peak rules?
# Unit    A labelled pair within assay or a genotype comparison within an ESC replicate
# Inputs  25f–k assays, 27 ESC calibration, 24b pooled scales, 92o and 94q03 corrections
# Outputs 94_claims/tables/numbers/ with pair-level estimates and corrected alternatives
# From research/R run   Rscript 94_claims/section_94q09_polycomb_pairs.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/claim_values.R")
out <- "94_claims/tables/numbers"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
original <- "25_assays/tables"
workbook <- "92_provenance/tables/overlay/assays"
me3 <- read.delim("94_claims/tables/me3/pair_changes.tsv") %>% filter(policy == "readable_unique")
esc <- read.delim("27_esc/tables/composition/nonvector/pair_effects.tsv")
other <- read.delim("24_scale/tables/lab_scale_other_marks.tsv")
screen <- read.delim(file.path(original, "selection/me3_selection_check.tsv"))
hox <- read.delim(file.path(original, "pairs/hox_check.tsv"))

# 94q09.1  Compare active sites by their adult H2AK119ub response
# The original five-significant-digit export preceded the four-pair mean.
# Repeat the comparison from the unrounded workbook-start recount.
paired <- function(root) {
  x <- read.delim(file.path(root, "reassignment/me3_active_pairings.tsv"))
  filter(x, pairing == "original") %>% arrange(ctrl)
}
before <- paired(original)
after <- paired(workbook)
stopifnot(identical(before$ctrl, after$ctrl), identical(before$mut, after$mut))
up <- published_digits(before$active_up, 5)
none <- published_digits(before$active_none, 5)
active <- data.frame(ctrl = before$ctrl, mut = before$mut,
   active_up = before$active_up, active_none = before$active_none,
   initial = before$active_up - before$active_none, updated = after$active_up - after$active_none)
print(active)
write_precise(active, file.path(out, "active_sites.tsv"))
claims <- list()
claims$up <- claim_values("me3_active_up_pairs", before$ctrl, c(1.08, 1.33, 1.14, .99),
   up, after$active_up, change = "workbook starts and full precision")
claims$none <- claim_values("me3_active_none_pairs", before$ctrl, c(.31, .94, .25, .40),
   none, after$active_none, change = "workbook starts and full precision")
claims$means <- claim_values("me3_active_means", c("gain", "uncalled"), c(1.14, .48),
   c(mean(up), mean(none)), c(mean(after$active_up), mean(after$active_none)),
   change = "workbook starts and full precision")

# 94q09.2  Keep class share, difference from quiet, and model-adjusted effects apart
# Three tables used distinct export precisions. Within a pair, an increase
# at active sites can coexist with a decrease inside me3-only domains.
adult <- filter(me3, stage == "adult", start_rule == "as_read") %>% arrange(pair)
revised <- filter(me3, stage == "adult", start_rule == "workbook") %>% arrange(pair)
labels <- c("me3_only", "ov_up", "active", "quiet")
raw <- vapply(adult[labels], function(x) mean(published_digits(x, 6)), 0)
consistent <- colMeans(revised[c("me3_only", "rd_up", "active", "quiet")])
claims$domains <- claim_values("me3_domain_pairs", adult$pair, c(-.25, -.29, -.09, -.32),
  published_digits(adult$me3_only, 6), revised$me3_only, change = "full precision")
claims$classes <- claim_values("me3_classes", labels, c(-.24, .56, .64, .06),
  raw, consistent, change = "readable overlay, workbook starts and full precision")
# The first 25h release used all four RING1B pairs and all-bin overlays.
# Reported values were exported to four significant digits. Also preserve
# the change from all pairs to the intended three independently of rounding.
keys <- function(root) read.delim(file.path(root, "pairs/key_numbers.tsv")) %>% filter(route == "pairs")
sets <- bind_rows(as_read = keys(original), workbook = keys(workbook), .id = "start_rule")
initial <- filter(sets, start_rule == "as_read", cohort == "all", release == "reported") %>%
  mutate(mean = published_digits(mean, 4))
current <- filter(sets, start_rule == "workbook", cohort == "primary", release == "readable")
values <- function(table, mark, quantities) {
  x <- filter(table, assay == mark, quantity %in% quantities)
  stopifnot(!anyDuplicated(x$quantity), setequal(x$quantity, quantities))
  x$mean[match(quantities, x$quantity)]
}
terms <- c("me3_only_minus_quiet", "adj_me3_only")
claims$scaled <- claim_values("me3_vs_quiet_scaled", terms, c(-.29, -.21),
   values(initial, "H3K27me3_adult", terms), values(current, "H3K27me3_adult", terms),
   change = "full precision")
share <- read.delim(file.path(original, "pairs/share_change_pp.tsv")) %>%
  filter(assay == "H3K27me3_adult", class == "me3_only", group == "all")
percent <- function(version) {
  d <- filter(share, release == version)
  c(d$ctrl_mean_share_pct, d$mut_mean_share_pct)
}
claims$percent <- claim_values("me3_share_pct", c("control", "mutant"), c(34, 29),
  published_digits(percent("reported"), 4), percent("readable"), 0, "percent of fragments", "full precision")
# The alternative regions are compared with quiet chromatin in every case.
# Use the adult control peak set as the like-for-like reference.
by_set <- screen %>% group_by(set) %>%
  summarise(mean = mean(domain_minus_quiet), negative = sum(domain_minus_quiet < 0), .groups = "drop")
print(by_set)
write_precise(by_set, file.path(out, "region_definitions.tsv"))
choices <- c("me3late2022", "p12_ctrl", "mut_adult")
claims$regions <- claim_values("me3_region_sets", choices, c(-.32, -.34, -.17),
   by_set$mean[match(choices, by_set$set)])

# 94q09.3  Test what the calibrated ESC example establishes
# A calibrated abundance and a share use different denominators. Keep
# the input-corrected spike factor alongside the fly-only sensitivity.
esc_me3 <- esc %>% filter(mark == "tri", mode == "all", mask == "esc",
                          group %in% c("me3_only", "quiet", "readable")) %>%
  select(pair, group, log2_share, log2_rx, log2_fly) %>% arrange(pair, group)
calibrated <- filter(esc_me3, group == "me3_only")
print(calibrated)
write_precise(esc_me3, file.path(out, "esc_calibration.tsv"))
claims$esc_raw <- claim_values("esc_me3_share", calibrated$pair, c(-.58, -.36), calibrated$log2_share)
claims$esc_spike <- claim_values("esc_me3_rx", calibrated$pair, c(-.12, .23), calibrated$log2_rx)
# These particular values pool all libraries before the laboratory ratio.
# The source table was rounded to three decimal places.
pooled <- function(mark_name, category) {
  z <- filter(other, mark == mark_name, class == category)
  c(z$lab_scale_pooled, z$share_scale_pooled)
}
other_means <- c(pooled("H3K27me3", "active"), pooled("H3K27me3", "me3_only"),
                 pooled("H3K27ac", "active"))
claims$other <- claim_values("other_marks_table",
  paste(rep(c("me3 active", "me3 domains", "ac active"), each = 2), c("lab", "share")),
  c(.84, .62, -.04, -.25, -.04, -.23), round(other_means, 3), other_means,
  change = "full precision")

# 94q09.4  Restrict RING1B to the three 260810 pairs
# A numerically negative Hox estimate need not be resolved beyond the
# control scatter. Retain the 260430 pair in the sensitivity table.
ring <- sets %>% filter(assay == "RING1B_adult",
              quantity %in% c("hox", "adj_hox", "adj_me3_only", "adj_ov_down", "adj_ov_up"))
print(filter(ring, release == "readable", start_rule == "workbook") %>%
        select(cohort, quantity, n_units, mean, min, max))
write_precise(ring, file.path(out, "RING1B_by_release.tsv"))
ub_hox <- function(table) c(values(table, "H2AK119ub_adult_reference", "hox"),
                            values(table, "H2AK119ub_P12", "hox"))
claims$hox_ub <- claim_values("hox_ub", c("adult", "P12"), c(-.63, -.45), ub_hox(initial),
  ub_hox(current), change = "full precision")
hox_terms <- c("hox", "adj_hox")
claims$hox_ring <- claim_values("hox_ring1b", hox_terms, c(-.66, -.34),
  values(initial, "RING1B_adult", hox_terms), values(current, "RING1B_adult", hox_terms),
  change = "three primary pairs and full precision")
claims$hox_me3 <- claim_values("hox_me3", "adult", -.07, values(initial, "H3K27me3_adult", "hox"),
  values(current, "H3K27me3_adult", "hox"), change = "full precision")
adjusted <- c("adj_me3_only", "adj_hox", "adj_ov_down", "adj_ov_up")
claims$ring <- claim_values("ring1b_scaled", adjusted, c(-.05, -.34, -.20, .40),
  values(initial, "RING1B_adult", adjusted), values(current, "RING1B_adult", adjusted),
  change = "three primary pairs, readable overlay and workbook starts")
young <- filter(hox, assay == "H3K27me3_P12")
claims$p12_me3 <- claim_values("hox_p12_me3_scaled", c("mean", "maximum", "minimum"),
   c(-.27, -.10, -.48), c(mean(young$adj_hox), max(young$adj_hox), min(young$adj_hox)))
claims$adult_me3 <- claim_values("hox_adult_me3_scaled", "mean", -.02,
   mean(hox$adj_hox[hox$assay == "H3K27me3_adult"]))

# 94q09.5  Test the P12 claim against every individual bound class
# Read 94q03 for the separate control-enrichment check. A fall of the
# combined shares does not require every constituent to fall.
fields <- c("quiet", "me3_only", "bivalent", "ov_down", "active", "ub_other", "flank", "ov_up")
p12 <- filter(me3, stage == "P12", start_rule == "as_read") %>% arrange(pair)
effects <- c(vapply(p12[fields], function(x) mean(published_digits(x, 6)), 0),
             published_digits(p12$quiet, 6))
updated <- filter(me3, stage == "P12", start_rule == "workbook") %>% arrange(pair)
replacements <- c(colMeans(updated[sub("^ov_", "rd_", fields)]), updated$quiet)
all_down <- all(colMeans(p12[c("active", "ub_other", "bivalent", "me3_only")]) < 0)
claims$young <- claim_values("p12_me3_weak_ip", c(fields, p12$pair), rep(NA_real_, 12),
  effects, replacements, 3, change = "readable overlay, workbook starts and full precision",
  wording = if (all_down) "MATCH" else "MISMATCH")
write_precise(bind_rows(claims), file.path(out, "polycomb.tsv"))
cat("Saved", length(claims), "Polycomb comparisons in", out, "\n")
