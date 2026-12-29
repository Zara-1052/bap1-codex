# 94_claims/section_94q14_hox_and_precision.R
# Which Hox effects exceed the local change, and what would a 12% difference require?
# Unit    A gene, a Hox cluster on one collection date, or a hypothetical animal
# Inputs  10 adjusted adult RNA, 28 specificity by date, assumed 10% between-animal CV
# Outputs 94_claims/tables/numbers/ with all Hox symbols, local contrasts and sample-size calculations
# From research/R run   Rscript 94_claims/section_94q14_hox_and_precision.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/numbers"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
rna <- read.delim("10_rna/tables/salmon_adult_adjusted_genes.tsv")
previous <- read.delim("28_specificity/tables/local/hox_by_date.tsv")
updated <- read.delim("28_specificity/tables/corrected/hox_by_date.tsv")
expected_change <- .12
assumed_CV <- .10
alpha <- .05
powers <- c(.8, .9)

# 94q14.1  Match the exact protein-coding-style symbols
# This is a name screen. Do not confuse having a row in the count table
# with eligibility for a genotype coefficient.
hox <- rna %>% filter(!is.na(gene_symbol), grepl("^Hox[a-d][0-9]+$", gene_symbol)) %>%
  select(gene_id, gene_symbol, chrom, start, end, in_model, baseMean, log2FoldChange, lfcSE, padj)
stopifnot(!anyDuplicated(hox$gene_id))
print(count(hox, in_model))
print(filter(hox, in_model))
write_precise(hox, file.path(out, "Hox_RNA.tsv"))

# 94q14.2  Keep measured me3 peaks separate from whole cluster spans
# Subtract each date's ±250 kb surround. Count negative changes inside
# each cluster before asking how large that change was on average.
pairs <- bind_rows(earlier = previous, revised = updated, .id = "version") %>%
  filter(region == "me3_peak_bins") %>% select(version, cluster, date, excess_local250)
stopifnot(!anyDuplicated(pairs[c("version", "cluster", "date")]))
local <- pairs %>% group_by(version, cluster) %>% summarise(dates = n(),
   mean = mean(excess_local250), negative = sum(excess_local250 < 0), .groups = "drop")
print(local)
write_precise(pairs, file.path(out, "Hox_dates.tsv"))
write_precise(local, file.path(out, "Hox_surround.tsv"))

# 94q14.3  Recover the design calculation without treating assumed variability as measured
# If the SD is 10% of the control mean, a 12% change gives standardized
# effect 1.2. Neither the track offset nor the regional contrasts estimate
# that between-animal SD. The calculation assumes independent equal groups.
effect <- expected_change / assumed_CV
power_for_n <- function(n, standardized = effect) {
  df <- 2 * n - 2
  critical <- qt(1 - alpha / 2, df)
  shift <- standardized * sqrt(n / 2)
  pt(-critical, df, ncp = shift) + pt(critical, df, ncp = shift, lower.tail = FALSE)
}
required <- bind_rows(lapply(powers, function(target) {
  size <- uniroot(function(n) power_for_n(n) - target, c(2, 10000), tol = 1e-10)$root
  data.frame(target, expected_change, assumed_CV, effect, alpha, n = size,
    per_group = ceiling(size), previous_power = power_for_n(floor(size)),
    achieved = power_for_n(ceiling(size)))
}))
# The quoted scales differ slightly from a literal twelve-percent effect.
ratios <- data.frame(log2 = c(.16, -.164), ratio = 2^c(.16, -.164))
print(ratios)
print(required)
write_precise(required, file.path(out, "assumed_power.tsv"))
write_precise(ratios, file.path(out, "scale_ratios.tsv"))
cat("Saved the measured Hox comparisons and assumed design calculation in", out, "\n")
