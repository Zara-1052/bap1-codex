# 94_claims/section_94q13_rounding.R
# Were the published peak gains and losses obtained by the same estimator?
# Unit    A reported two-decimal number and its source measurement
# Inputs  94q03,05,07,09 pair and distance data, 25h Hox and key numbers
# Outputs 94_claims/tables/numbers/ with single rounding and candidate double rounding
# From research/R run   Rscript 94_claims/section_94q13_rounding.R

suppressPackageStartupMessages(library(dplyr))
source("94_claims/claim_values.R")
out <- "94_claims/tables/numbers"
scales <- read.delim(file.path(out, "peak_estimators.tsv"))
adult <- read.delim("94_claims/tables/me3/pair_changes.tsv") %>%
  filter(start_rule == "as_read", policy == "readable_unique", stage == "adult")
keys <- read.delim("25_assays/tables/pairs/key_numbers.tsv")
hox <- read.delim("25_assays/tables/pairs/hox_check.tsv")
distance <- read.delim("94_claims/tables/distance/distance_effects.tsv")
esc <- read.delim(file.path(out, "esc_calibration.tsv"))

# 94q13.1  Compare the two routes on the very same reported pair
# The lab scale uses the plotted track directly. The other route adds
# the mean offset to a fragment-based share difference. Report both.
peak <- filter(scales, method %in% c("track", "depth_plus_offset", "workbook_track")) %>%
  mutate(printed_up = sprintf("%+.2f", up), printed_down = sprintf("%+.2f", down),
         up_matches = printed_up == "+0.44", down_matches = printed_down == "-0.79")
print(peak)
write_precise(peak, file.path(out, "quoted_peaks.tsv"))
track <- filter(peak, method == "track")
# Use unrounded values for the first step and the rounded three-place
# display for the second. This tests one possible source of the wording.
# A half-away-from-zero second rounding emulates rounding by eye.
compare_value <- function(label, stated, source) {
  stopifnot(length(label) == length(stated), length(label) == length(source), all(is.finite(source)))
  intermediate <- as.numeric(sprintf("%.3f", source))
  twice <- sign(intermediate) * floor(abs(intermediate) * 100 + .5 + 1e-12) / 100
  data.frame(label, stated, source, intermediate, once = as.numeric(sprintf("%.2f", source)), twice,
             matched = !is.na(stated) & as.numeric(sprintf("%.2f", source)) == stated,
             possible_double_rounding = !is.na(stated) & twice == stated & twice != as.numeric(sprintf("%.2f", source)))
}
checks <- list()
checks$track <- compare_value(c("track loss", "track gain"), c(-.79, .44), c(track$down, track$up))
fields <- c("ov_up", "quiet", "me3_only", "active")
checks$me3 <- compare_value(paste("me3", fields), c(.56, .06, -.24, .64), colMeans(adult[fields]))
adjusted <- filter(keys, cohort == "all", release == "reported", assay == "H3K27me3_adult",
                   route == "pairs", quantity == "adj_me3_only")
checks$scaled <- compare_value("scaled me3", -.21, published_digits(adjusted$mean, 4))

# 94q13.2  Hox, quiet bins and the ESC variants
checks$hox <- compare_value(c("Hox P12", "Hox adult"), c(-.45, -.63),
    c(mean(hox$log2_share_ratio[hox$assay == "H2AK119ub_P12"]),
      mean(hox$log2_share_ratio[hox$assay == "H2AK119ub_adult_reference"])))
quiet <- filter(distance, start_rule == "as_read", set == "quiet_only")
checks$bins <- compare_value(c("quiet >500kb", "quiet 5-10kb"), c(-.29, .36),
                             quiet$mean[match(c(">500kb", "5-10kb"), quiet$distance)])
for (rep in c("rep1", "rep2")) {
  d <- filter(esc, group == "me3_only", pair == rep)
  expected <- if (rep == "rep1") c(-.58, -.12, NA_real_) else c(-.36, .23, NA_real_)
  checks[[rep]] <- compare_value(paste(rep, c("share", "input and fly", "fly only")),
                                  expected, c(d$log2_share, d$log2_rx, d$log2_fly))
}
comparison <- bind_rows(checks)
print(comparison)
cat("Possible double rounding at", sum(comparison$possible_double_rounding), "values\n")
write_precise(comparison, file.path(out, "two_decimals.tsv"))
cat("Saved the rounding and scale comparisons in", out, "\n")
