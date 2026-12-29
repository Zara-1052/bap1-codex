# 94_claims/historical/section_94q12b_precision_attempts.R
# Why did treating unlike precisions as one check create two extra discrepancies?
# Historical comparison only. Use 94q12 for the final assessment.
# Unit    A reported group of values, one number per component
# Inputs  94q12 individual components and judgments
# Outputs 94_claims/historical/ with the first completed 65 checks and the two obsolete groupings
# From research/R run   Rscript 94_claims/historical/section_94q12b_precision_attempts.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/historical"
x <- read.delim("94_claims/tables/numbers/comparison.tsv")
decisions <- read.delim("94_claims/tables/numbers/decisions.tsv")

# 94q12b.1  Separate formatting from rounding to tens
# The first run failed while formatting the already rounded count with
# a negative number of decimal places. The rounding operation itself is valid.
size <- filter(x, id == "n_canonical")
size$text <- sprintf("%+.0f", round(size$then, -1L))
print(size[c("then", "digits", "text")])
write_precise(size, file.path(out, "tens.tsv"))

# 94q12b.2  Put the groups back together as in the earlier console table
# Genic and intergenic differences were reported to two decimal places.
# The first comparison used the three places of their combined estimate.
# Gene percentages were reported to the nearest integer, while their
# companion median log ratios were reported to two places.
combined <- filter(x, id %in% c("comparator_all_unmarked", "comparators_inter_genic",
                                "fig1M_median", "fig1M_pct_negative")) %>%
  mutate(earlier_group = if_else(startsWith(id, "fig1M"), "fig1M", "comparators_dates"),
         earlier_digits = if_else(earlier_group == "fig1M", 2L, 3L),
         earlier_match = abs(round(then, earlier_digits) - stated) < 10^(-earlier_digits) / 2 + 1e-12)
first <- combined %>% group_by(earlier_group) %>% summarise(
  status = if (all(earlier_match)) "MATCH" else "MISMATCH", .groups = "drop")
earlier <- bind_rows(filter(decisions, !id %in% combined$id) %>% select(id, status),
                     rename(first, id = earlier_group))
print(select(combined, id, label, then, stated, earlier_digits, earlier_match, digits, matched))
print(count(earlier, status))
write_precise(combined, file.path(out, "combined_precision.tsv"))
write_precise(earlier, file.path(out, "earlier_decisions.tsv"))
cat("Saved the earlier statement groupings in", out, "\n")
