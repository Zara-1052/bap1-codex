# 40_spatial/section_40f_geometry.R
# Can the center gain 5hmCG when its hydroxymethylated share falls?
# Unit: selected adult ATAC peak, with separate chromosome and pool checks.
# Inputs: 40a valid summits, 40d exact locus sums and profiles.
# Outputs: 40_spatial/tables/ composition, signs, effect and interval tables.
# Working directory: research/R
# Rscript 40_spatial/section_40f_geometry.R

source("40_spatial/center_and_flanks.R")
source("08_pool_models/chromosome_risks.R")
tables <- "40_spatial/tables"
anchors <- selected_anchors()
exact <- readRDS("40_spatial/panels/atac_exact.rds")
stopifnot(identical(exact$rows, anchors$row))
draws <- draw_autosomes(chromosomes, 5000L, 70124L)
colnames(draws) <- chromosomes
saveRDS(draws, file.path(tables, "geometry_draws.rds"))
# Match Cartesian product order, last stratum cycling fastest.
flips <- as.matrix(expand.grid(rep(list(c(-1,1)),4)))[,4:1]

# 1. If S is the sum of typed percentages and f is its 5hmCG share, then
# H = S f. Split the change symmetrically into the average share times
# the change in sum and the average sum times the change in share.
decompose <- function(ctrl_total, mut_total, ctrl_h, mut_h) {
  f0 <- ctrl_h / ctrl_total
  f1 <- mut_h / mut_total
  quantity <- (f0 + f1) * (mut_total - ctrl_total) / 2
  composition <- (ctrl_total + mut_total) * (f1 - f0) / 2
  observed <- mut_h - ctrl_h
  stopifnot(max(abs(observed - quantity - composition)) < 1e-9)
  data.frame(shift_in_sum = quantity, shift_in_share = composition, total = observed,
    ctrl_h_share = 100 * f0, mut_h_share = 100 * f1, share_change = 100 * (f1 - f0))
}
# Historical downstream profile decomposition used nine significant
# digits from the plotted data. Retain all original unrounded profiles.
profiles <- data.table::fread(file.path(tables, "atac_profiles.tsv.gz"), data.table = FALSE)
primary <- profiles[profiles$subset == "primary", ]
by_distance <- lapply(split(primary, primary[c("group","unit")]), function(d) {
  total <- d[d$mark == "sum", ]
  h <- d[d$mark == "hmc", ]
  stopifnot(identical(total$distance, h$distance))
  decimal <- function(x) as.numeric(sprintf("%.9g", x))
  parts <- decompose(decimal(total$adult_ctrl), decimal(total$adult_mut),
                     decimal(h$adult_ctrl), decimal(h$adult_mut))
  data.frame(parts, distance = total$distance, group = total$group, unit = total$unit)
})
write_precise(dplyr::bind_rows(by_distance), file.path(tables, "profile_composition.tsv"))

# 2. Each eligible peak contributes its own mean. Store the same profile
# in the 16 biological pools before forming any group contrast.
band_values <- function(band) {
  n <- exact$counts[, band]
  values <- exact$sums[, band, ] / (10 * n)
  m <- values[, seq(1,32,2)]
  h <- values[, seq(2,32,2)]
  colnames(m) <- colnames(h) <- sample_ids
  list(mc = m, hmc = h, sum = m + h)
}
core <- band_values("core")
flank <- band_values("flank")
difference <- Map(`-`, core, flank)
sets <- with(anchors, list(all = rep(TRUE, nrow(anchors)), higher_support = n_core >= 3 & n_flank >= 6,
                          isolated = isolated, distal = tss_dist > 2000 & !cgi & !ctcf_peak))

# 3. Whole-chromosome resampling retains every occurrence of every peak
# on the resampled chromosome. Both marks use identical draw weights.
bootstrap <- function(values, chr) {
  numerator <- rowsum(values, chr)[chromosomes, , drop = FALSE]
  denominator <- tabulate(match(chr, chromosomes), length(chromosomes))
  (draws %*% numerator) / as.vector(draws %*% denominator)
}
percentiles <- function(x) unname(quantile(x, c(.025, .975)))
adult_change <- function(values, i) changes(four_groups(values[i, , drop = FALSE]))[, "adult"]
traces <- locus <- exchanges <- local <- batches <- components <- endpoint <- list()
for (group in c("gain", "loss", "other")) for (name in names(sets)) {
  i <- which(anchors$direction == group & sets[[name]])
  chr <- anchors$chrom[i]
  header <- data.frame(group, subset = name, n = length(i))
  center <- sapply(core, adult_change, i = i)
  outside <- sapply(flank, adult_change, i = i)
  gap <- center[, "hmc"] - outside[, "hmc"]
  for (threshold in c(0,1,2,5)) {
    t <- threshold + 1e-7
    h_up <- center[, "hmc"] > t
    h_down <- center[, "hmc"] < -t
    m_up <- center[, "mc"] > t
    m_down <- center[, "mc"] < -t
    locus[[length(locus)+1L]] <- data.frame(header, threshold,
       core_h_up = sum(h_up), core_h_down = sum(h_down),
       core_both_up = sum(h_up & m_up), core_both_down = sum(h_down & m_down),
       flank_m_up_h_down = sum(outside[,"mc"] > t & outside[,"hmc"] < -t),
       h_up_core_down_flank = sum(h_up & outside[,"hmc"] < -t),
       h_down_core_up_flank = sum(h_down & outside[,"hmc"] > t),
       contrast_positive = sum(gap > t), contrast_negative = sum(gap < -t),
       positive_all4 = sum(h_up & m_up & outside[,"mc"] > t & outside[,"hmc"] < -t),
       negative_all4 = sum(h_down & m_down & outside[,"mc"] < -t & outside[,"hmc"] > t))
  }
  bands <- list(core = core, flank = flank, core_minus_flank = difference)
  for (region in names(bands)) {
    key <- paste(group,name,region)
    data <- lapply(bands[[region]], function(y) y[i, , drop = FALSE])
    means <- sapply(data, colMeans)
    changes_adult <- list()
    for (mark in marks) {
      y <- data[[mark]]
      x <- changes(four_groups(y))
      changes_adult[[mark]] <- x[, "adult"]
      draws_summary <- bootstrap(x, chr)
      bounds <- apply(draws_summary, 2, percentiles)
      traces[[paste(key,mark)]] <- data.frame(header, region, mark, effect = colnames(x),
        mean = colMeans(x), median = apply(x, 2, median), b_lo = bounds[1, ], b_hi = bounds[2, ], row.names = NULL)

      # 4. Agreement between the two batches is measured across loci.
      # The additional t intervals compare adult mutants to each control
      # endpoint without assuming paired mice across ages.
      b1 <- rowMeans(y[, c(13,15)]) - rowMeans(y[, c(9,11)])
      b2 <- rowMeans(y[, c(14,16)]) - rowMeans(y[, c(10,12)])
      u <- round(b1 * 1e7) / 1e7
      v <- round(b2 * 1e7) / 1e7
      batches[[paste(key,mark)]] <- data.frame(header, region, mark, cross_pearson = cor(u,v),
        cross_spearman = cor(u,v,method = "spearman"), same_sign = mean(u*v > 0),
        positive_both = mean(u > 0 & v > 0), negative_both = mean(u < 0 & v < 0))
      if (region != "core_minus_flank") {
        for (ref in c("early_ctrl","adult_ctrl")) {
          observed <- means[13:16, mark]
          baseline <- means[if (ref == "early_ctrl") 1:4 else 9:12, mark]
          test <- t.test(observed, baseline, var.equal = FALSE)
          endpoint[[paste(key,mark,ref)]] <- data.frame(header, region, mark, ref, adult_mut = mean(observed),
            ref_mean = mean(baseline), difference = mean(observed) - mean(baseline),
            lo = test$conf.int[1], hi = test$conf.int[2])
        }
      }
    }
    # All 16 sign assignments within sex and batch, including the actual
    # labels. They describe sensitivity, without assuming random assignment.
    by_chr <- rowsum(do.call(cbind, changes_adult), chr)[chromosomes, ]
    number <- tabulate(match(chr, chromosomes), length(chromosomes))
    local[[key]] <- data.frame(header, region, chrom = chromosomes, n_in_chr = number,
                               by_chr / number, row.names = NULL)
    signed <- flips %*% (means[13:16, ] - means[9:12, ]) / 4
    exchanges[[key]] <- data.frame(header, region, permutation = 0:15, observed = (0:15) == 15, signed)
    if (region == "core_minus_flank") next
    split_effect <- function(s, h) {
      sm <- four_groups(s)
      hm <- four_groups(h)
      decompose(sm[,3], sm[,4], hm[,3], hm[,4])
    }
    overall <- split_effect(matrix(means[,"sum"], nrow = 1), matrix(means[,"hmc"], nrow = 1))
    samples <- split_effect(bootstrap(data$sum, chr), bootstrap(data$hmc, chr))
    q <- vapply(samples, percentiles, numeric(2))
    components[[key]] <- data.frame(header, region, component = names(overall),
       value = as.numeric(overall[1, ]), b_lo = q[1, ], b_hi = q[2, ], row.names = NULL)
  }
}
results <- list(genome_uncertainty = traces, locus_signs = locus, adult_sign_flips = exchanges,
                by_chromosome = local, batch_concordance = batches, composition = components,
                control_endpoints = endpoint)
for (name in names(results)) {
  data <- dplyr::bind_rows(results[[name]])
  write_precise(data, file.path(tables, paste0(name, ".tsv")))
  cat(name, nrow(data), "rows\n")
}
print(dplyr::bind_rows(components)[1:12, ])
cat("Saved genomic, batch and composition checks in", tables, "\n")
