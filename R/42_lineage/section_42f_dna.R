# 42_lineage/section_42f_dna.R
# Does the spatial DNA response follow the same transition as acetylation?
# Unit: a fixed class of paired sites in one evoC pool. Values in percentage points.
# Inputs: 01a pools, 42b atlas markers, 42d core, near and local window means.
# Outputs: 42_lineage/tables/paired_dna.rds, evoc_{libraries,effects}.tsv.gz
# Working directory: research/R
# Rscript 42_lineage/section_42f_dna.R

suppressPackageStartupMessages(library(dplyr))
source("shared/age_effects.R")
source("shared/precision.R")
source("shared/spatial_totals.R")
source("42_lineage/states.R")
tables <- "42_lineage/tables"
sites <- readRDS(file.path(tables,"anchors.rds"))
pools <- dna_pools()
zones <- c("core","flank","core_minus_flank")
marks <- c("mc","hmc","sum")
data.table::setDTthreads(2L)

# 1. Recover integer sums before subtracting the inner 1,001 bp from the
# 4,001 bp total. The middle band is excluded from the flanking estimate.
dna <- paired_dna(tables, pools)
saveRDS(dna, file.path(tables, "paired_dna.rds"))
sets <- state_sets(sites)
late <- sets$primary[[mature63]]
audit <- data.frame(peak = sites$peak[late], center = dna$n_core[late], flank = dna$n_flank[late],
                    paired = dna$paired[late])
print(head(audit))
print(head(filter(audit, !paired)))
used <- late[dna$paired[late]]
center_h <- colMeans(dna$core$hmc[used, ])
flank_h <- colMeans(dna$flank$hmc[used, ])
p63 <- cbind(center_h, flank_h, spatial = center_h - flank_h)
print(p63)
print(pool_effects(p63, pools))

# 2. For each retained state we need 50 reference sites, of which 30
# must support both windows. Every included locus gets equal weight.
profile <- function(rows) {
  included <- rows[dna$paired[rows]]
  if (length(included) < 30) return(NULL)
  bind_rows(lapply(zones, function(zone) {
    means <- lapply(dna[[zone]], function(x) colMeans(x[included, , drop = FALSE]))
    data.frame(means, sample_id = pools$sample_id, n = length(included), n_source = length(rows),
               zone, ncg_core = sum(dna$n_core[included]), ncg_flank = sum(dna$n_flank[included]),
               row.names = NULL)
  }))
}
by_subset <- lapply(sets, function(groups) bind_rows(lapply(groups, profile), .id = "ref_type"))
libraries <- bind_rows(by_subset, .id = "subset") %>%
  left_join(pools, by = "sample_id", relationship = "many-to-one")
write_precise(libraries, file.path(tables,"evoc_libraries.tsv.gz"))
print(libraries %>% filter(subset == "primary", zone == "core") %>%
        distinct(ref_type,n_source,n,ncg_core,ncg_flank))

# 3. Fit the state-specific effect and the difference between two states.
# In each case form one outcome per pool before fitting the genotype term.
state_contrasts <- function(group_means) {
  by_state <- split(group_means, group_means$ref_type)
  states <- names(by_state)
  compare <- bind_rows(data.frame(first = states, second = "none"), pairs) %>%
    filter(first %in% states, second %in% c("none", states))
  evaluate <- function(i) {
    first <- compare$first[i]
    second <- compare$second[i]
    a <- by_state[[first]]
    stopifnot(identical(a$sample_id, rep(pools$sample_id, length(zones))))
    values <- as.matrix(a[marks])
    n0 <- 0L
    if (second != "none") {
      b <- by_state[[second]]
      stopifnot(identical(a$sample_id, b$sample_id), identical(a$zone,b$zone))
      values <- values - as.matrix(b[marks])
      n0 <- b$n[1]
    }
    data.frame(zone = a$zone, first, second, n1 = a$n[1], n0,
               mark = rep(marks, each = nrow(a)), sample = a$sample_id, value = as.vector(values))
  }
  bind_rows(lapply(seq_len(nrow(compare)), evaluate))
}
contrasts <- bind_rows(lapply(by_subset, state_contrasts), .id = "subset")
header <- contrasts %>% filter(sample == pools$sample_id[1]) %>% select(-sample, -value)
stopifnot(identical(contrasts$sample, rep(pools$sample_id, nrow(header))))
scores <- matrix(contrasts$value, nrow = nrow(pools), dimnames = list(pools$sample_id,NULL))
effects <- bind_cols(header[rep(seq_len(nrow(header)),3), ], pool_effects(scores,pools))
print(effects %>% filter(first == mature63, zone == "core_minus_flank", age == "adult",
                         mark == "hmc", second %in% c("none",mature14,diff14)) %>%
        select(subset,first,second,n1,n0,delta,lo,hi))
write_precise(effects, file.path(tables,"evoc_effects.tsv.gz"))
cat("Saved", nrow(effects), "DNA comparisons in", tables, "\n")
