# 94_claims/section_94q36b_equal_size.R
# What can “matched n” mean if many pairs have the same pooled count?
# Unit    One eligible adult interchromosomal pair with two RING1B anchors
# Inputs  39s1 counts and observed/expected values, 39r4 genotype-specific selections
# Outputs 94_claims/tables/final/ with ties, fractional weights and exact-size limits
# From research/R run   Rscript 94_claims/section_94q36b_equal_size.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
contacts <- "39_trans/tables"
available <- read.delim(file.path(contacts, "pooled_pixels.tsv.gz"))
selections <- read.delim(file.path(contacts, "ring_selection.tsv"))
pixels <- filter(available, valid)
stopifnot(!anyDuplicated(pixels[c("i","j")]), all(pixels$pooled == pixels$c_mut + pixels$c_ctrl))
targets <- filter(selections, source == "adult_union",
                  policy %in% c("q_file", "installed", "actual_grid"))

# 94q36b.1  Keep every pair above the last rank and inspect the ties
# The historical 15 and 20 cutoffs only bracket the desired sample
# size. For the exact comparison below each tied pair has the same
# chance of inclusion. Neither genotype breaks the tie.
target <- targets$n_finite[targets$policy == "q_file"]
last_count <- sort(pixels$pooled, decreasing = TRUE)[target]
certain <- filter(pixels, pooled > last_count)
tied <- filter(pixels, pooled == last_count)
slots <- target - nrow(certain)
print(data.frame(eligible = nrow(pixels), target, last_count, certain = nrow(certain),
                 ties = nrow(tied), slots, inclusion_probability = slots / nrow(tied)))
print(head(tied))
write_precise(tied, file.path(out, "trans_tied_pairs.tsv"))

# 94q36b.2  No random draw is necessary
# The possible number of losses follows a hypergeometric distribution
# within the tied group. For a range on the paired median, insert either
# the smallest or largest available tied values. These are worst cases,
# not confidence limits and not alternative selection rules.
loss_distribution <- function(k) {
  losses <- sum(tied$log2 < 0)
  other <- nrow(tied) - losses
  chosen <- seq.int(max(0, k - other), min(k, losses))
  data.frame(added_losses = chosen, probability = dhyper(chosen, losses, other, k),
    fraction = (sum(certain$log2 < 0) + chosen) / (nrow(certain) + k))
}
distribution <- loss_distribution(slots)
print(range(distribution$fraction))
print(sum(distribution$fraction * distribution$probability))

# 94q36b.3  Ratios of sums require a separate bound
# At a proposed ratio r, the smallest possible numerator minus r
# times denominator selects the k smallest contributions M_i − r C_i.
# Its zero gives the minimum ratio since every denominator is positive.
# Selecting the k largest instead gives the maximum. Both quantities
# use unclipped O/E. The paired medians use the original clipped changes.
ratio_limit <- function(k, largest) {
  difference <- function(r) {
    values <- tied$oe_mut - r * tied$oe_ctrl
    chosen <- head(sort(values, decreasing = largest), k)
    sum(certain$oe_mut) - r * sum(certain$oe_ctrl) + sum(chosen)
  }
  high <- (sum(certain$oe_mut) + sum(tied$oe_mut)) / sum(certain$oe_ctrl)
  log2(uniroot(difference, c(0, high + 1), tol = 1e-13)$root)
}

# 94q36b.4  Hold the analysis population fixed while varying target size
# The same pooled count is tied at the boundary for all three targets.
# The middle summed comparison is a ratio of expected sums, which
# generally differs from the expectation of a ratio.
equal_size <- function(n) {
  k <- n - nrow(certain)
  stopifnot(k > 0, k <= nrow(tied), sum(certain$oe_ctrl) > 0)
  chance <- k / nrow(tied)
  losses <- loss_distribution(k)
  weighted_mut <- sum(certain$oe_mut) + chance * sum(tied$oe_mut)
  weighted_ctrl <- sum(certain$oe_ctrl) + chance * sum(tied$oe_ctrl)
  x <- c(certain$log2, head(sort(tied$log2), k))
  y <- c(certain$log2, head(sort(tied$log2, decreasing = TRUE), k))
  data.frame(n_finite = n, last_count, certain = nrow(certain), ties = nrow(tied),
    slots = k, chance, lowest_fraction = min(losses$fraction),
    expected_fraction = sum(losses$fraction * losses$probability), highest_fraction = max(losses$fraction),
    median_low = median(x), median_high = median(y),
    summed_low = ratio_limit(k, FALSE), log2_expected_sums = log2(weighted_mut / weighted_ctrl),
    summed_high = ratio_limit(k, TRUE))
}
sizes <- bind_rows(lapply(targets$n_finite, equal_size))
table <- targets %>% select(policy, n_finite, fraction_weaker, median_log2, log2_ratio_sums) %>%
  left_join(sizes, by = "n_finite", relationship = "one-to-one")
print(table)
write_precise(distribution, file.path(out, "trans_loss_distribution.tsv"))
write_precise(table, file.path(out, "trans_equal_size.tsv"))
cat("Saved the supplementary equal-size comparisons in", out, "\n")
