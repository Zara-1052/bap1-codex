# 93_rechecks/section_93e3_strand_scores.R
# Does the strand with a higher DNMT3A score lose more of its advantage after deletion?
# Unit    A normal-gain CpG with observations on both strands in a given GSE67292 library
# Inputs  93e2 paired sites and 59dn01 oriented scores across 4,096 flanks
# Outputs 93_rechecks/tables/cerebellum/ with the model inputs, slopes and chromosome interval
# From research/R run   Rscript 93_rechecks/section_93e3_strand_scores.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
source("93_rechecks/pool_comparisons.R")
source("93_rechecks/strand_regression.R")
out <- "93_rechecks/tables/cerebellum"
observed <- read.delim(file.path(out, "paired_gains.tsv.gz"))
scores <- read.delim("59_cerebellar_dnmt/tables/scores.tsv.gz") %>% arrange(code)
terms <- c("A", "B", "TM", "D1")

# 93e3.1  Establish the units before fitting
# Each column has already been scaled to the SD of single-strand scores
# over all flanks and then differenced between orientations. For an opposite
# word the score should reverse sign. Its own SD need not be one.
stopifnot(identical(scores$code, 0:4095), all(scores$comp[scores$comp + 1L] == scores$code))
units <- bind_rows(lapply(terms, function(term) {
  x <- scores[[term]]
  reverse <- x[scores$comp + 1L]
  data.frame(term, max_reversal_error = max(abs(x + reverse)),
             oriented_sd = sqrt(mean((x - mean(x))^2)))
}))
print(units)
stopifnot(all(units$max_reversal_error < 1e-12))
write_precise(units, file.path(out, "score_units.tsv"))

# 93e3.2  Examine one floxed control before combining screens
# The response is a percentage-point difference. DNMT3A, DNMT3B,
# TET, DNMT1 and the two displaced controls enter one model together.
design <- make_directional_data(observed, scores)
example <- filter(design, lib == "flox1", screen == 11)
print(head(select(example, chrom, position, plus_m, plus_n, minus_m, minus_n, strand_gap, word, A)))
first <- lm(strand_gap ~ A + B + TM + D1 + A21 + TM21, data = example)
print(coef(first))
write_precise(design, file.path(out, "design.tsv.gz"))

# 93e3.3  Refit the same model after each chromosome omission
fits <- library_slopes(design)
per_library <- fits %>% filter(drop == "full") %>% group_by(lib) %>%
  summarise(minimum = min(n), maximum = max(n), average_A = mean(slope), .groups = "drop")
contrast <- difference_in_slopes(fits)
print(per_library)
print(contrast$interval)
write_precise(fits, file.path(out, "slopes.tsv.gz"))
write_precise(per_library, file.path(out, "library_slopes.tsv"))
write_precise(contrast$screen, file.path(out, "slope_differences.tsv"))
write_precise(contrast$chromosome, file.path(out, "slope_omissions.tsv"))
write_precise(contrast$interval, file.path(out, "slope_interval.tsv"))
cat("Saved fitted slopes in single-strand score units in", out, "\n")
