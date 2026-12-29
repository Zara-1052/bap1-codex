# 40_spatial/section_40d_profiles.R
# Does the shape around an ATAC summit depend on equal-site versus equal-peak weighting?
# Unit: a 100 bp bin, within one library and a specified peak subset.
# Inputs: 40a, 40c site keys, 01b CpG calls and 01e WGBS counts.
# Outputs: 40_spatial/tables/atac_profile*.tsv.gz, panels/atac_exact.rds.
# Working directory: research/R
# Rscript 40_spatial/section_40d_profiles.R

source("40_spatial/center_and_flanks.R")
tables <- "40_spatial/tables"
panels <- "40_spatial/panels"
anchors <- selected_anchors()
starts <- seq(-2450L, 2450L, by = 100L)
centers <- starts + 50L
workers <- as.integer(Sys.getenv("BAP1_WORKERS", "2"))
subsets <- with(anchors, list(primary = rep(TRUE, nrow(anchors)), isolated = isolated,
  distal = tss_dist > 2000 & !cgi, enhancer = wt_active_enh, proximal = tss_dist <= 2000,
  no_chr6_8 = !chrom %in% c("chr6","chr8"), dense = n_core >= 3 & n_flank >= 6))

# 1. Aggregate integer thousandths by distance band. This route starts
# from actual site membership, independent of the nested-window subtraction.
# The 100 bp profile is signed from −2450 through +2449 relative to the
# summit. The original sequence of starts runs through +2450, producing
# one additional bin at +2500. Preserve that bin for exact reproduction.
sum_bins <- function(values, id, n) {
  out <- matrix(0, n, ncol(values), dimnames = list(NULL, colnames(values)))
  if (length(id)) {
    partial <- rowsum(values, id, reorder = FALSE)
    out[as.integer(rownames(partial)), ] <- partial
  }
  out
}
profile_chromosome <- function(chr) {
  day <- atac_sites(chr, complete_only = TRUE)
  x <- day$key
  global <- x$idx + 1L
  which_peak <- which(anchors$chrom == chr)
  peak <- match(global, which_peak)
  stopifnot(!anyNA(peak), all(anchors$row[global] == x$row))
  distance <- abs(x$dist)
  zone <- 1L + (distance > 200L) + (distance > 500L) + (distance > 2000L)
  k <- peak + length(which_peak) * (zone - 1L)
  counts <- matrix(tabulate(k, 4L * length(which_peak)), ncol = 4L)
  totals <- sum_bins(day$fractions, k, length(counts))
  dim(totals) <- c(dim(counts), length(fraction_names))
  stopifnot(all(counts[, 1] == anchors$n_core[which_peak]), all(counts[, 3] == anchors$n_flank[which_peak]))

  # 2. A peak contributing five sites has weight 1/5 per site for the
  # equal-peak curve. The other curve weights all five equally with all
  # sites at other peaks. Selection can vary across profile bins.
  bin <- (x$dist - starts[1]) %/% 100L + 1L
  use <- bin >= 1 & bin <= length(starts)
  bin <- bin[use]
  id <- global[use]
  values <- day$fractions[use, , drop = FALSE]
  pair <- bin + (peak[use] - 1L) * length(starts)
  multiplicity <- tabulate(pair)[pair]
  weight <- 1 / multiplicity
  rows <- list()
  for (group in c("loss","gain","other")) for (subset in names(subsets)) {
    chosen <- subsets[[subset]][id] & anchors$direction[id] == group
    bins <- bin[chosen]
    nsites <- tabulate(bins, length(starts))
    n <- sum_bins(matrix(weight[chosen], ncol = 1), bins, length(starts))[, 1]
    stopifnot(max(abs(n - round(n))) < 1e-5)
    raw <- values[chosen, , drop = FALSE]
    for (unit in c("site","peak")) {
      q <- if (unit == "site") raw else raw * weight[chosen]
      sums <- sum_bins(q, bins, length(starts))
      rows[[paste(group,subset,unit)]] <- data.frame(sums, chrom = chr, group, subset, unit,
            distance = centers, nsites, npeaks = as.integer(round(n)), check.names = FALSE)
    }
  }
  cat(chr, nrow(x), "complete observations\n")
  list(ids = which_peak, counts = counts, sums = totals, profile = dplyr::bind_rows(rows))
}
daily <- parallel::mclapply(chromosomes, profile_chromosome, mc.cores = workers, mc.preschedule = FALSE)
if (!all(vapply(daily, is.list, TRUE))) stop("Check the failed chromosome in daily")
counts <- matrix(0L, nrow(anchors), length(zones), dimnames = list(NULL,zones))
sums <- array(0, c(nrow(anchors), length(zones), length(fraction_names)), dimnames = list(NULL,zones,fraction_names))
for (part in daily) {
  counts[part$ids, ] <- part$counts
  sums[part$ids, , ] <- part$sums
}
saveRDS(list(counts = counts, sums = sums, rows = anchors$row), file.path(panels, "atac_exact.rds"))
profile <- dplyr::bind_rows(lapply(daily, "[[", "profile"))
write_precise(profile, file.path(tables, "atac_profile_sums_by_chrom.tsv.gz"))

# 3. Normalize only after combining chromosomes, using the denominator
# specific to this weight definition. The response is in percentage points.
profile_means <- function(df) {
  index <- match(df$distance, centers)
  denominator <- if (df$unit[1] == "site") df$nsites else df$npeaks
  n <- rowsum(denominator, index)[,1]
  numerator <- rowsum(as.matrix(df[fraction_names]), index)
  pp <- numerator / n / 10
  stopifnot(all(n > 0))
  rates <- list(mc = pp[, seq(1, 32, 2)], hmc = pp[, seq(2, 32, 2)])
  rates$sum <- rates$mc + rates$hmc
  output <- lapply(names(rates), function(mark) {
    y <- rates[[mark]]
    colnames(y) <- sample_ids
    average <- four_groups(y)
    contrasts <- changes(average)
    adult <- genotype_fit(t(y), "adult")
    half <- qt(.975, adult$df) * adult$se
    data.frame(group = df$group[1], subset = df$subset[1], unit = df$unit[1], mark,
        distance = centers, nsites = rowsum(df$nsites, index)[,1], npeaks = rowsum(df$npeaks,index)[,1],
        delta = adult$delta, lo = adult$delta - half, hi = adult$delta + half,
        p12 = contrasts[, "p12"], interaction = contrasts[, "interaction"],
        ctrl_dev = contrasts[, "wt_maturation"], mut_dev = contrasts[, "mut_maturation"],
        average, y, check.names = FALSE)
  })
  dplyr::bind_rows(output)
}
profiles <- dplyr::bind_rows(lapply(split(profile, profile[c("group","subset","unit")]), profile_means))
example <- subset(profiles, group == "loss" & subset == "primary" & unit == "peak" & mark == "hmc")
print(example[abs(example$distance) <= 300, c("distance","nsites","npeaks","adult_ctrl","adult_mut","delta","lo","hi")])
write_precise(profiles, file.path(tables, "atac_profiles.tsv.gz"))
cat("Saved", nrow(profiles), "profile measurements in", tables, "\n")
