# 93_rechecks/historical/section_93e4_double_difference.R
# How much did the first review's score-unit error shrink the paired A slope?
# Historical comparison only. Use 93e3 for the intended analysis.
# Unit    The same two-sided normal-gain dyad and library as in 93e3
# Inputs  93e2 paired sites, 93e3 fitted slopes, 59dn01 oriented scores
# Outputs 93_rechecks/historical/ with the mis-scaled slopes and their changes
# From research/R run   Rscript 93_rechecks/historical/section_93e4_double_difference.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("93_rechecks/pool_comparisons.R")
source("93_rechecks/strand_regression.R")
inputs <- "93_rechecks/tables/cerebellum"
out <- "93_rechecks/historical"
scores <- read.delim("59_cerebellar_dnmt/tables/scores.tsv.gz") %>% arrange(code)
paired <- read.delim(file.path(inputs, "paired_gains.tsv.gz"))
correct <- read.delim(file.path(inputs, "slopes.tsv.gz"))
intended <- read.delim(file.path(inputs, "slope_interval.tsv"))

# 93e4.1  Historical error
# The reviewer treated an oriented difference as a single-direction
# measurement. Scaling by the column SD and subtracting the complement
# a second time multiplies this regressor by 2 / SD. The complete first
# source version did not survive. Recreate the stated operation explicitly.
doubled <- scores
for (term in c("A", "B", "TM", "D1")) {
  x <- scores[[term]]
  scaled <- x / sqrt(mean((x - mean(x))^2))
  doubled[[term]] <- scaled - scaled[scores$comp + 1L]
}
ratio <- sqrt(mean((scores$A - mean(scores$A))^2)) / 2
cat("Expected historical to corrected slope ratio", ratio, "\n")
historical <- make_directional_data(paired, doubled)
initial <- library_slopes(historical)
first <- difference_in_slopes(initial)

# 93e4.2  Quantify the change for every fitted slope
comparison <- initial %>% left_join(correct, by = c("lib", "screen", "drop"),
    suffix = c("_initial", "_corrected"), relationship = "one-to-one") %>%
  mutate(slope_change = slope_corrected - slope_initial,
         scaling_residual = slope_initial - ratio * slope_corrected,
         sign_changed = sign(slope_initial) != sign(slope_corrected))
stopifnot(all(comparison$n_initial == comparison$n_corrected),
          max(abs(comparison$scaling_residual)) < 1e-10)
per_library <- comparison %>% filter(drop == "full") %>% group_by(lib) %>%
  summarise(initial = mean(slope_initial), corrected = mean(slope_corrected),
            change = corrected - initial, .groups = "drop")
intervals <- bind_rows(double_difference = first$interval, single_strand_units = intended, .id = "version")
print(per_library)
print(intervals)
write_precise(comparison, file.path(out, "slope_change.tsv.gz"))
write_precise(per_library, file.path(out, "library_change.tsv"))
write_precise(intervals, file.path(out, "score_correction.tsv"))
cat("Saved historical error and correction together in", out, "\n")
