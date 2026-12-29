# 40_spatial/section_40e_pilot_chemistry.R
# Do four shallow WGBS libraries support the same local changes in total?
# Unit: a shared CpG occurrence at a selected ATAC peak, then a pilot
# mouse or a pair of pilot mice. The four pairings share observations.
# Inputs: 40a and 40c, including both measurements linked at each position.
# Outputs: 40_spatial/panels/wgbs.rds and tables/wgbs_*.tsv
# Working directory: research/R
# Rscript 40_spatial/section_40e_pilot_chemistry.R

source("40_spatial/center_and_flanks.R")
tables <- "40_spatial/tables"
anchors <- selected_anchors()
samples <- c("ctrl_3139", "ctrl_3200", "mut_3201", "mut_3391")
pairs <- data.frame(control = rep(1:2, each = 2), mutant = rep(3:4, 2))
n <- nrow(anchors)
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "2"))

# 1. Keep the coverage-weighted result for each pilot, then restrict
# to identical CpGs within each pair and finally across all four mice.
# Each record's key is its summit and distance band.
pilot_totals <- function(chr) {
  x <- atac_sites(chr, complete_only = TRUE)
  id <- which(anchors$chrom == chr)
  row <- x$key$idx + 1L
  stopifnot(all(anchors$row[row] == x$key$row))
  peak <- match(row, id)
  distance <- abs(x$key$dist)
  zone <- 1L + (distance > 200) + (distance > 500) + (distance > 2000)
  address <- zone + 4L * (peak - 1L)
  modified <- x$pilot[, paste0(samples, "_m")]
  depth <- modified + x$pilot[, paste0(samples, "_u")]
  rate <- modified / depth
  # The two typed modifications come from the same evoC dyad. The
  # coverage correction below uses their pooled reference value only.
  total <- x$fractions[, seq(17,31,2)] + x$fractions[, seq(18,32,2)]
  control <- rowMeans(total[, 1:4]) / 1000
  mutant <- rowMeans(total[, 5:8]) / 1000
  expected <- (control + mutant) / 2
  delta <- mutant - control

  # Return a [zone, statistic, peak] array for the current chromosome.
  pool_by_peak <- function(values, keep) {
    a <- matrix(0, 4 * length(id), ncol(values))
    v <- rowsum(values[keep, , drop = FALSE], address[keep], reorder = FALSE)
    a[as.integer(rownames(v)), ] <- v
    aperm(array(a, c(4, length(id), ncol(values))), c(1,3,2))
  }
  library <- array(0, c(4,4,3,length(id)))
  paired <- array(0, c(4,4,4,length(id)))
  for (j in 1:4) {
    y <- cbind(depth[,j], modified[,j], expected * depth[,j])
    library[j, , , ] <- pool_by_peak(y, rep(TRUE, nrow(y)))
    a <- pairs$control[j]
    b <- pairs$mutant[j]
    use <- depth[,a] > 0 & depth[,b] > 0
    paired[j, , , ] <- pool_by_peak(cbind(1, rate[,a], rate[,b], delta), use)
  }
  common <- pool_by_peak(cbind(1, rate, delta), rowSums(depth > 0) == 4)
  cat(chr, length(id), "peaks,", sum(common[,1,]), "shared pilot occurrences\n")
  list(id = id, library = library, paired = paired, common = common)
}
per_chr <- parallel::mclapply(chromosomes, pilot_totals, mc.cores = workers, mc.preschedule = FALSE)
if (!all(vapply(per_chr, is.list, TRUE))) stop("Check failed chromosome in per_chr")
library_totals <- array(0, c(4,4,3,n))
paired <- array(0, c(4,4,4,n))
common <- array(0, c(4,6,n))
for (x in per_chr) {
  library_totals[, , , x$id] <- x$library
  paired[, , , x$id] <- x$paired
  common[, , x$id] <- x$common
}
saveRDS(list(library = library_totals, paired = paired, common = common, rows = anchors$row),
        "40_spatial/panels/wgbs.rds")

# 2. Read-weighted and peak-weighted estimates differ even on one
# library. WGBS and evoC share donors, so the adjusted estimate and
# pair comparisons check chemistry at the observed loci.
subsets <- with(anchors, list(primary = rep(TRUE,nrow(anchors)), isolated = isolated,
  distal = tss_dist > 2000 & !cgi, no_chr6_8 = !chrom %in% c("chr6","chr8"),
  more_CpGs = n_core >= 3 & n_flank >= 6))
single <- by_pair <- shared <- list()
for (subset in names(subsets)) for (group in c("gain","loss","other")) {
  take <- which(subsets[[subset]] & anchors$direction == group)
  for (k in seq_along(zones)) {
    label <- data.frame(subset, group, zone = zones[k], n_peaks = length(take))
    for (i in seq_along(samples)) {
      sample <- samples[i]
      depth <- library_totals[i, k, 1, take]
      modified <- library_totals[i, k, 2, take]
      expected <- library_totals[i, k, 3, take]
      hit <- depth > 0
      single[[length(single)+1L]] <- data.frame(label, sample, genotype = sub("_.*", "", sample),
         n_peaks_hit = sum(hit), n_observed = sum(depth), modified = sum(modified),
         bs_percent = 100 * sum(modified) / sum(depth),
         peak_weight = 100 * mean(modified[hit] / depth[hit]),
         pooled_evoC_expected = 100 * sum(expected) / sum(depth),
         adjusted = 100 * (sum(modified) - sum(expected)) / sum(depth))
      a <- paired[i,k,,take]
      hit <- a[1,] > 0
      shared_n <- sum(a[1,])
      change <- a[3,] - a[2,]
      by_pair[[length(by_pair)+1L]] <- data.frame(label, ctrl = samples[pairs$control[i]], mut = samples[pairs$mutant[i]],
         n_peaks_hit = sum(hit), n_shared_cpg = shared_n, bs_wt = 100 * sum(a[2,]) / shared_n,
         bs_mut = 100 * sum(a[3,]) / shared_n, delta = 100 * sum(change) / shared_n,
         evoc_delta = 100 * sum(a[4,]) / shared_n, delta_per_peak = 100 * mean(change[hit] / a[1,hit]),
         evoc_per_peak = 100 * mean(a[4,hit] / a[1,hit]))
    }
    across <- rowSums(common[k,,take])
    stopifnot(across[1] > 0)
    shared[[length(shared)+1L]] <- data.frame(label, n_shared_cpg = across[1],
       n_peaks_hit = sum(common[k,1,take] > 0), as.list(setNames(100 * across[2:5] / across[1], samples)),
       evoc_delta = 100 * across[6] / across[1],
       delta = 50 * (across[4] + across[5] - across[2] - across[3]) / across[1])
  }
}
one <- dplyr::bind_rows(single)
pairs_summary <- dplyr::bind_rows(by_pair)
four <- dplyr::bind_rows(shared)
print(subset(four, subset == "primary" & zone %in% c("core","flank")))
fields <- c("bs_percent","peak_weight","pooled_evoC_expected","adjusted")
values <- lapply(split(one, one[c("subset","group","zone")]), function(d) {
  delta <- colMeans(d[d$genotype == "mut",fields]) - colMeans(d[d$genotype == "ctrl", fields])
  data.frame(d[1,c("subset","group","zone")], as.list(delta))
})
write_precise(one, file.path(tables, "wgbs_library.tsv"))
write_precise(pairs_summary, file.path(tables, "wgbs_pair.tsv"))
write_precise(four, file.path(tables, "wgbs_all_four.tsv"))
write_precise(dplyr::bind_rows(values), file.path(tables, "wgbs_delta.tsv"))
cat("Saved pilot measurements and same-site sensitivity tables in", tables, "\n")
