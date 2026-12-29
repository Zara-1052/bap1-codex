# 94_claims/historical/section_94q13b_earlier_labels.R
# Why did the first rounding check give a peak-loss estimate of −0.65?
# Historical error only. Use 94q13 for the corrected calculation.
# Unit    A plotting-scale estimate within an adult collection date or an ESC replicate
# Inputs  24f date estimates and 27 ESC composition measurements
# Outputs 94_claims/historical/ with the mixed scale and mark-name diagnostics
# From research/R run   Rscript 94_claims/historical/section_94q13b_earlier_labels.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/historical"
trace <- read.delim("24_scale/tables/trace/date_effects.tsv")
esc <- read.delim("27_esc/tables/composition/nonvector/pair_effects.tsv")

# 94q13b.1  A suffix search did not separate shares from plotted totals
# Both tables contain one row per date plus a mean. Preserve the rows
# behind the first reported averages and the corrected four-date result.
by_scale <- trace %>% group_by(scale) %>% summarise(rows = n(), up = mean(ub_up), down = mean(ub_down),
                                                   .groups = "drop")
mixed <- filter(trace, endsWith(scale, "rnorm"))
revised <- filter(trace, scale == "lab_rnorm", date != "mean_over_dates")
versions <- bind_rows(mixed = mixed, corrected = revised, .id = "version") %>%
  group_by(version) %>% summarise(up = mean(ub_up), down = mean(ub_down), .groups = "drop")
print(by_scale)
print(versions)
write_precise(by_scale, file.path(out, "four_scales.tsv"))
write_precise(versions, file.path(out, "mixed_scales.tsv"))

# 94q13b.2  Check the empty H3K27me3 selection
# The lost program's failed label is unknown. The ordinary biological
# name illustrates the empty selection. The table actually uses "tri".
qualified <- filter(esc, group == "me3_only", mode == "all", mask == "esc")
hits <- data.frame(label = c("H3K27me3", "tri"), rows = c(sum(qualified$mark == "H3K27me3"),
                                                           sum(qualified$mark == "tri")))
print(hits)
write_precise(hits, file.path(out, "ESC_labels.tsv"))
cat("Saved earlier error diagnostics in", out, "\n")
