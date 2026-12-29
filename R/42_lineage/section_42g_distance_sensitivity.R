# 42_lineage/section_42g_distance_sensitivity.R
# What changes when every annotated gene start defines proximity?
# Unit: a within-library state contrast or a held-out adult collection.
# Inputs: 42b distances, 42d near signal, 42f paired DNA, 20d ATAC counts.
# Outputs: 42_lineage/tables/distance_check_effects.tsv.gz,
# distance_check_atac.tsv, distance_deciles.rds, distance_consequences.tsv.
# Working directory: research/R
# Rscript 42_lineage/section_42g_distance_sensitivity.R

suppressPackageStartupMessages(library(dplyr))
source("shared/age_effects.R")
source("shared/precision.R")
source("shared/quantile_bins.R")
source("42_lineage/states.R")
source("43_specificity/atac_collections.R")
tables <- "42_lineage/tables"
tracks <- primary_tracks()
pools <- dna_pools()
sites <- readRDS(file.path(tables,"anchors.rds"))
dna <- readRDS(file.path(tables,"paired_dna.rds"))
data.table::setDTthreads(2)
distance <- data.table::fread(file.path(tables,"distance_check.tsv.gz"), data.table = FALSE, na.strings = "NA")
signal <- as.matrix(readRDS(file.path(tables,"near.rds"))[tracks$track])
stopifnot(all(distance$chrom == sites$chrom), all(distance$center == sites$center),
          all(distance$primary == sites$primary))
masks <- list(primary = distance$primary, strict = distance$strict)

# 1. The original description said all genes. Preserve the actual coding
# filter as the historical baseline and apply the broader rule separately.
print(distance %>% count(primary,strict))
state_effects <- function(mask) {
  chromatin <- dna_values <- list()
  for (i in seq_len(nrow(transitions))) {
    a <- which(mask & sites$ref_type == transitions$first[i])
    b <- which(mask & sites$ref_type == transitions$second[i])
    chromatin[[i]] <- data.frame(transitions[i, ], n1 = length(a), n0 = length(b))
    chromatin[[i]]$score <- list(log2(colMeans(signal[a, ]) / colMeans(signal[b, ])))
    # DNA must be observed in the core and both flanks combined.
    u <- a[dna$paired[a]]
    v <- b[dna$paired[b]]
    for (m in c("mc","hmc","sum")) {
      x <- dna$core_minus_flank[[m]]
      entry <- data.frame(transitions[i, ], n1 = length(u), n0 = length(v), mark = paste0("spatial_",m))
      entry$score <- list(colMeans(x[u, ]) - colMeans(x[v, ]))
      dna_values[[length(dna_values) + 1L]] <- entry
    }
  }
  lab <- bind_rows(chromatin)
  pools_by_state <- bind_rows(dna_values)
  lab_fits <- track_effects(do.call(cbind,lab$score),tracks)
  pool_fits <- pool_effects(do.call(cbind,pools_by_state$score),pools)
  combine <- function(header, fitted) {
    index <- rep(seq_len(nrow(header)), length.out = nrow(fitted))
    bind_cols(select(header,-score)[index, ],fitted)
  }
  bind_rows(combine(lab,lab_fits), combine(pools_by_state,pool_fits))
}
effects <- bind_rows(lapply(masks, state_effects), .id = "mask")
write_precise(effects,file.path(tables,"distance_check_effects.tsv.gz"))
delta <- effects %>% select(mask, first, second, mark, age, n1, n0, delta, se, lo, hi) %>%
  tidyr::pivot_wider(names_from = mask, values_from = c(n1,n0,delta,se,lo,hi)) %>%
  mutate(change = delta_strict - delta_primary,
         sign_change = sign(delta_primary) != sign(delta_strict),
         interval_change = (lo_primary * hi_primary <= 0) != (lo_strict * hi_strict <= 0))
print(filter(delta, mark == "ac", age == "adult_minus_P12") %>% select(first,second,delta_primary,delta_strict))
print(count(delta, sign_change,interval_change))
write_precise(delta, file.path(tables, "distance_consequences.tsv"))

# 2. Rerank the eligible 401 bp loci separately under each filter. Select
# the two extreme ATAC deciles in one collection and measure their
# accessibility ratio in the other. Chapter 43 expands this to all bins.
libraries <- atac_libraries()
dates <- sort(unique(libraries$collection))
atac <- fragment_signal("lineage",sites,libraries)$core
results <- bins <- list()
for (mask in names(masks)) {
  for (train in dates) {
    test <- setdiff(dates,train)
    selection <- collection_change(atac,libraries,train)
    eligible <- which(masks[[mask]] & dna$paired & selection$mean_signal >= 10)
    decile <- quantile_bins(selection$change[eligible],10,drop_duplicates = FALSE)
    low <- eligible[decile == 1]
    high <- eligible[decile == 10]
    tag <- paste(mask,train)
    bins[[tag]] <- data.frame(row = eligible, decile)
    ratio <- log2(colMeans(atac[low, ]) / colMeans(atac[high, ]))
    held <- libraries$collection == test
    test_atac <- mean(ratio[held & libraries$gt == "mut"]) - mean(ratio[held & libraries$gt == "ctrl"])
    h <- dna$core_minus_flank$hmc
    interval <- adult_interval(colMeans(h[low, ]) - colMeans(h[high, ]), pools)
    results[[tag]] <- data.frame(mask,train,test,n = length(eligible), n_low = length(low), n_high = length(high),
       spatial_hmc = interval$delta, low = interval$lo, high = interval$hi, test_atac)
  }
}
atac_effects <- bind_rows(results)
print(atac_effects)
saveRDS(bins,file.path(tables,"distance_deciles.rds"))
write_precise(atac_effects,file.path(tables,"distance_check_atac.tsv"))
cat("Both TSS definitions saved in", tables, "\n")
