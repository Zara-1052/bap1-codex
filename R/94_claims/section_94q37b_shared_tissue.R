# 94_claims/section_94q37b_shared_tissue.R
# Does agreement in a mean strand change imply agreement at each CpG?
# Unit    One shared pool, screened dyad, or sequence-slope summary
# Inputs  01f adult contributors, 58m sequence scaling, 79c shared-site profiles
# Outputs 94_claims/tables/final/ with shared pool counts, correlations and residual slopes
# From research/R run   Rscript 94_claims/section_94q37b_shared_tissue.R

suppressPackageStartupMessages(library(dplyr))
source("shared/precision.R")
out <- "94_claims/tables/final"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
records <- read.delim("01_measurements/tables/deep_EM_evoC.tsv")
slopes <- read.delim("58_evoc/tables/scale.tsv")
shared <- read.delim("79_same_sites/tables/agreement_sites.tsv")

# 94q37b.1  Check donor overlap by tag before counting assays
# Three tagged mice contributed to each pool. The linked files describe
# two measurements of the eight adult pools. Counting either as new
# animals would overstate the number of independent observations.
donors <- records %>% group_by(condition, sex, batch, sample, em_sample) %>%
   summarise(animals = n_distinct(tag), tags = paste(sort(tag), collapse = ","), .groups = "drop")
stopifnot(!anyDuplicated(records$tag), !anyDuplicated(donors$sample), !anyDuplicated(donors$em_sample))
print(donors)
cat(nrow(donors), "pools from", sum(donors$animals), "adult contributors\n")
write_precise(donors, file.path(out, "strand_shared_donors.tsv"))

# 94q37b.2  Compare summaries across the four overlapping screens
# At each depth floor, the pooled changes in strand gap are in
# percentage points. The Pearson correlation compares effects across
# CpGs. Average the four correlations, without multiplying support
# by four or assigning independence to the correlated screens.
support <- shared %>% group_by(depth) %>%
  summarise(screens = n_distinct(screen), minimum_sites = min(sites), maximum_sites = max(sites),
    mean_evoC = mean(evoC), mean_EM = mean(EM), mean_r = mean(r),
    r_low = min(r), r_high = max(r), .groups = "drop")
print(support)
write_precise(support, file.path(out, "strand_site_support.tsv"))

# 94q37b.3  Distinguish a sequence-slope residual from the gap at a site
# Use normal gains and the same non-gain training background. The A
# coefficient is in percentage points per SD of the strand score. The
# comparison here uses chromosome intervals. The multiplier was fitted
# without the test chromosome in 58m.
residual <- slopes %>% filter(group == "gain", background == "other",
                           stat %in% c("A_after_scale", "multiplier")) %>%
  transmute(method, stat, value, lo, hi, spans_zero = lo <= 0 & hi >= 0)
print(residual)
write_precise(residual, file.path(out, "strand_residual.tsv"))
cat("Saved tissue and strand evidence in", out, "\n")
