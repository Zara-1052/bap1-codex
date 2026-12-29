# 94_claims/section_94q44_fresh_read.R
# How large is a scale effect compared with what a hypothetical assay could detect?
# Unit    One regional class, comparison design, or independent animal in a hypothetical group
# Inputs  94q42 class means, 25h readable shares and dilution check, 28w detectable ratios
# Outputs 94_claims/tables/first/ with relative magnitudes and explicit power assumptions
# From research/R run   Rscript 94_claims/section_94q44_fresh_read.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/first"
pairs <- "25_assays/tables/pairs"
summaries <- read.delim(file.path(out, "class_summary.tsv"))
shares <- read.delim(file.path(pairs, "share_change_pp.tsv"))
dilution <- read.delim(file.path(pairs, "dilution_check.tsv"))
sensitivity <- read.delim("28_spike/tables/precision/detectable_change.tsv")
assumed_cv <- .10
group_changes <- c(.12, .15, .17)
target <- .8
alpha <- .05

# 94q44.1  Compare changes in the same log units
# Quiet intergenic estimates slightly exceed the informal upper
# endpoint of three. Retain the calculation using the rounded values
# printed in the second written review beside the unrounded estimates.
display <- data.frame(class = c("me3_only","quiet_genic","quiet_inter"),
          depth_print = c(-.165,-.21,-.13), lab_print = c(-.435,-.48,-.40))
relative <- display %>% left_join(summaries, by = "class", relationship = "one-to-one") %>%
  transmute(class, depth_mean, lab, ratio = lab / depth_mean,
            depth_print, lab_print, displayed_ratio = lab_print / depth_print)
print(relative)
write_precise(relative,file.path(out,"relative_losses.tsv"))

# 94q44.2  Does the simple dilution comparison add an independent test?
# These values use the same quiet reads as the original contrast.
# Keep each class's share in percent separate from a change in points.
grown <- shares %>% filter(assay == "H2AK119ub_adult_reference", release == "reported",
                     group == "all", class %in% c("active","quiet","me3_only","bivalent")) %>%
  select(class, ctrl_mean_share_pct, mut_mean_share_pct, change_pct_points)
expected <- dilution %>% filter(release == "reported") %>%
  select(class, lambda, expected_R_dilution, observed_mean_R)
properties <- left_join(grown, expected, by = "class", relationship = "one-to-one") %>%
  mutate(excess = observed_mean_R - expected_R_dilution,
         ratio_of_means = mut_mean_share_pct / ctrl_mean_share_pct)
stopifnot(nrow(properties) == 4L, sum(is.finite(properties$excess)) == 3L)
print(properties)
write_precise(properties,file.path(out,"dilution_support.tsv"))

# 94q44.3  Which empirical contrasts produced the 27–49% range?
# A six-pair comparison, four dates or a model adjusted for date can
# have different precision even when all use the same 12 libraries.
existing <- sensitivity %>% filter(mark == "H2AK119ub") %>%
   transmute(unit, df, se, approximate_percent = 100 * (approx_ratio - 1),
             exact_percent = 100 * (exact_ratio - 1))
print(existing)
write_precise(existing,file.path(out,"detectable_change.tsv"))

# 94q44.4  The assay proposal assumed an independent-sample CV
# The original arithmetic used fixed normal quantiles of 1.96 and
# 0.84. The finite-sample calculation uses a noncentral t reference
# with equal sample size and equal variance in both groups. This
# assumed variability does not follow from the E. coli comparisons.
design <- data.frame(change = group_changes, cv = assumed_cv, alpha, target) %>%
  mutate(d = change / cv, approximate = 2 * (1.96 + .84)^2 / d^2,
         n_normal = ceiling(approximate))
sample_size <- function(d) {
  power.t.test(delta = d, sd = 1, power = target, sig.level = alpha, type = "two.sample",
               alternative = "two.sided", strict = TRUE, tol = 1e-11)$n
}
design$exact <- vapply(design$d, sample_size, numeric(1))
design$per_genotype <- ceiling(design$exact)
design$power_at_three <- vapply(design$d, function(d) {
   power.t.test(n = 3, delta = d, sd = 1, sig.level = alpha,
     type = "two.sample", alternative = "two.sided", strict = TRUE)$power
}, 0)
print(design)
write_precise(design,file.path(out,"power_scenarios.tsv"))
cat("Saved the first reading's arithmetic in", out, "\n")
