# 08_pool_models/section_08f_paired_risks.R
# Is enrichment at H2AK119ub gains larger for total modified CG than for 5mCG?
# Unit: a common peak set with paired mark measurements, plus a pool contrast.
# Inputs: historical 07c adult peaks, the sex and sex-plus-batch models in 08b.
# Outputs: 08_pool_models/tables/{paired_risks,peak_effects,peak_pools}.tsv
# and paired_draws.rds for exact chromosome resampling multiplicities.
# Working directory: research/R
# Rscript 08_pool_models/section_08f_paired_risks.R

suppressPackageStartupMessages(library(dplyr))
source("08_pool_models/chromosome_risks.R")
source("shared/precision.R")
tables <- "08_pool_models/tables"
read_data <- function(path) data.table::fread(path, na.strings = "NA", check.names = FALSE, data.table = FALSE)
x <- read_data("07_regional_counts/historical/adult_peaks_records.tsv.gz")
samples <- read.delim("07_regional_counts/tables/adult_samples.tsv")
marks <- c("mc","hmc","modc")
chromosomes <- paste0("chr", 1:19)
ref <- x$Annotation == "K119ub_Invariant"
# This secondary analysis indexed autosomes in numeric order, unlike 08d.
weights <- draw_autosomes(chromosomes, repetitions = 10000L, seed = 971511L)
colnames(weights) <- chromosomes
saveRDS(weights, file.path(tables, "paired_draws.rds"))

# 1. Reuse the chromosome multiplicities for both groups and all outcomes.
# Divide the sum by the number of included peaks *within* each draw.
draw_means <- function(use, values) {
  values <- as.matrix(values)
  stopifnot(nrow(values) == nrow(x), length(use) == nrow(x))
  chromosome <- x$chrom[use]
  number <- tabulate(match(chromosome, chromosomes), nbins = length(chromosomes))
  totals <- rowsum(values[use, , drop = FALSE] * 1, chromosome)[chromosomes, , drop = FALSE]
  copies <- rbind(rep(1L, 19), weights)
  (copies %*% totals) / as.vector(copies %*% number)
}
estimate <- function(draw) {
  q <- quantile(draw[-1], c(.025,.975), names = FALSE)
  data.frame(value = unname(draw[1]), lo = q[1], hi = q[2])
}
depth <- as.matrix(x[paste0(samples$sample_id, "_total_c")])
by_pool <- lapply(setNames(marks, marks), function(mark)
  as.matrix(x[paste0(samples$sample_id, "_", mark)]) / depth * 100)
by_pool$untyped <- by_pool$modc - by_pool$mc - by_pool$hmc
gain <- x$Annotation == "K119ub_Up"
total_effect <- rowMeans(by_pool$modc[, 5:8]) - rowMeans(by_pool$modc[, 1:4])
print(estimate((draw_means(gain, total_effect) - draw_means(ref, total_effect))[,1]))

# 2. Within each peak compare the two success indicators before taking
# the difference between peak groups. A larger count in the first mark
# can reflect both shared positives and positives found only in that mark.
comparisons <- changes <- observations <- list()
for (design in c("sex", "sex_batch")) {
  fits <- read_data(file.path("08_pool_models/historical", paste0("peaks_", design, "_models.tsv.gz"))) %>%
    filter(method == "edgeR", mark != "share")
  by_mark <- split(fits, fits$mark)
  stopifnot(all(vapply(by_mark, function(f) identical(f$source_idx, x$source_idx), TRUE)))
  for (category in c("K119ub_Up", "K119ub_Down")) for (subset in c("all", "clean")) {
    direction <- if (category == "K119ub_Up") 1 else -1
    use <- subset == "all" | x$analysis
    a <- use & x$Annotation == category
    b <- use & ref
    labels <- data.frame(design, category, subset, n_target = sum(a), n_ref = sum(b))
    thresholds <- c(edgeR = NA_real_, point = 1e-7, one = 1, five = 5)
    for (rule in names(thresholds)) {
      if (design == "sex" && rule != "edgeR") next
      outcome <- sapply(marks, function(mark) {
        m <- by_mark[[mark]]
        if (rule == "edgeR") m$q < .05 & direction * m$beta > 0 else direction * m$delta > thresholds[rule]
      })
      stopifnot(!anyNA(outcome))
      excess <- 100 * (draw_means(a, outcome) - draw_means(b, outcome))
      for (pair in list(c("modc","mc"), c("modc","hmc"), c("mc","hmc"))) {
        j <- pair[1]
        k <- pair[2]
        u <- outcome[, j]
        v <- outcome[, k]
        diff <- estimate(excess[, j] - excess[, k])
        comparisons[[length(comparisons) + 1L]] <- data.frame(labels, rule, first = j, second = k,
          target_first = sum(a & u), target_second = sum(a & v), ref_first = sum(b & u), ref_second = sum(b & v),
          first_difference = excess[1,j], second_difference = excess[1,k], diff,
          target_both = sum(a & u & v), target_first_only = sum(a & u & !v), target_second_only = sum(a & !u & v),
          ref_both = sum(b & u & v), ref_first_only = sum(b & u & !v), ref_second_only = sum(b & !u & v))
      }
    }

    # 3. Separate variation over four pool comparisons from sensitivity
    # to which chromosomes enter. These estimates use no fitted coefficient.
    if (design == "sex") next
    for (mark in names(by_pool)) {
      y <- by_pool[[mark]]
      target <- colMeans(y[a, ])
      reference <- colMeans(y[b, ])
      gap <- target - reference
      contrast <- gap[5:8] - gap[1:4]
      half <- qt(.975, 3) * sd(contrast) / 2
      delta <- rowMeans(y[, 5:8]) - rowMeans(y[, 1:4])
      spread <- estimate((draw_means(a, delta) - draw_means(b, delta))[,1])
      stopifnot(abs(mean(contrast) - spread$value) < 1e-10)
      observations[[length(observations) + 1L]] <- data.frame(labels, mark, sample = samples$sample_id,
            gt = samples$condition, batch = samples$batch, sex = samples$sex,
            target, ref = reference, diff = gap, row.names = NULL)
      changes[[length(changes) + 1L]] <- data.frame(labels, mark, target_mean = mean(delta[a]),
        target_median = median(delta[a]), target_p10 = quantile(delta[a], .1, names = FALSE),
        target_p90 = quantile(delta[a], .9, names = FALSE), ref_mean = mean(delta[b]),
        ref_median = median(delta[b]), ref_p10 = quantile(delta[b], .1, names = FALSE),
        ref_p90 = quantile(delta[b], .9, names = FALSE), batch1 = mean(contrast[c(1,3)]),
        batch2 = mean(contrast[c(2,4)]), min_pair = min(contrast), max_pair = max(contrast),
        library_lo = mean(contrast) - half, library_hi = mean(contrast) + half, spread)
    }
  }
}
pairs <- bind_rows(comparisons)
print(pairs %>% filter(subset == "all", design == "sex_batch", first == "modc", second == "mc") %>%
        select(category, rule, first_difference, second_difference, value, lo, hi))
write_precise(pairs, file.path(tables, "paired_risks.tsv"))
write_precise(bind_rows(changes), file.path(tables, "peak_effects.tsv"))
write_precise(bind_rows(observations), file.path(tables, "peak_pools.tsv"))
cat("Saved paired risk differences and pool contrasts in", tables, "\n")
